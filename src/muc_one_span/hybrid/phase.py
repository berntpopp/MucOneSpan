"""S4: split a length peak only when >= min_linked_sites linked, strand-consistent events agree.

Ported from the prototype ``hetsplit.py`` (site table, candidate sites, linkage); the
site table lives in ``phase_sites``. Deviation: groups are formed by a majority vote
over the linked events; the prototype's EM read phasing (``phase_reads``) is not ported.

A site's "minor" allele is chosen per site, so two linked sites can point in opposite
directions. Each linked site is therefore oriented against a reference site (the most
balanced, largest af * (1 - af)) by the sign of phi along the linkage graph before any
read votes. Sites are counted per consensus column, so one unit type that differs from
its neighbour at several non-touching bases yields several linked events (D5).

Every tunable is a validated ``HybridSettings`` field taken from the ``settings``
argument; nothing is defaulted from ``DEFAULT_SETTINGS``.
"""

from __future__ import annotations

import math
import random
from collections import Counter, deque
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

from muc_one_span.config import RepeatDictionary
from muc_one_span.hybrid.allele_fields import flank_references
from muc_one_span.hybrid.known_events import KnownEventSites
from muc_one_span.hybrid.phase_quality import guarded_but_explained, quality_sites
from muc_one_span.hybrid.phase_sites import (
    FLANK_KINDS,
    Meta,
    Site,
    candidates,
    events,
    features,
    run_excess_sites,
    run_observations,
    selected_features,
    strand_biased_sites,
    top_site,
)
from muc_one_span.hybrid.run_minor import Clean, run_minor_sites
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.hybrid.stats import binom_upper_tail
from muc_one_span.settings import HybridSettings

# Basis of a peak left unsplit with fewer linked events than min_linked_sites.
UNCONFIRMED_SINGLE_SITE = "unconfirmed_single_site"
_SINGLE_FLANK_NOISE_RATE = 0.05
_SINGLE_FLANK_ALPHA = 0.0005
_SINGLE_FLANK_MIN_STRAND_COV = 2


@dataclass
class PhaseResult:
    """Groups of members and the basis of the (non-)split.

    ``basis`` is "none", "linked_sites", "unconfirmed_single_site" (fewer linked events
    than ``min_linked_sites``) or "unconfirmed_group_size" (a linked split whose smaller
    group is below ``het_min_group``). ``unassigned`` holds members of a split that are
    informative at no linked event or tie between the groups; the caller reassigns them.
    ``run_excess`` holds, for a peak with no candidate site ("none"), the run sites that
    clear only the lower safety floor (``phase_sites.run_excess_sites``), and
    ``strand_biased`` its column and insertion sites refused only for strand bias
    (``phase_sites.strand_biased_sites``); they never split the peak, and the engine
    uses them only to block a negative call. ``quality_associated`` holds the candidate
    sites of an unsplit peak dropped as explained by a low-accuracy read subset
    (``phase_quality.quality_sites``, only when ``quality_filter`` was set).
    ``quality_single_event`` (Task 15k, only when ``single_event_quality`` was set) is
    the unconfirmed result of the same peak without such sites, offered when the sites
    kept form exactly one event; the caller may split on it (``single_event``).
    """

    groups: list[list[SpanRead]]
    basis: str
    sites: list[dict[str, Any]] = field(default_factory=list)
    candidate: dict[str, Any] | None = None
    unassigned: list[SpanRead] = field(default_factory=list)
    run_excess: list[dict[str, Any]] = field(default_factory=list)
    strand_biased: list[dict[str, Any]] = field(default_factory=list)
    run_minor: list[dict[str, Any]] = field(default_factory=list)
    quality_associated: list[dict[str, Any]] = field(default_factory=list)
    quality_single_event: PhaseResult | None = None


def _signed_phi(pairs: list[tuple[int, int]]) -> float:
    """Signed phi correlation of two binary indicators over the reads informative for both."""
    a = sum(1 for x, y in pairs if x and y)
    b = sum(1 for x, y in pairs if x and not y)
    c = sum(1 for x, y in pairs if not x and y)
    d = len(pairs) - a - b - c
    den = math.sqrt((a + b) * (c + d) * (a + c) * (b + d))
    return (a * d - b * c) / den if den else 0.0


def _indicator(f: dict[Site, Any], s: dict[str, Any]) -> int | None:
    """1 for the site's minor allele, 0 for its major, None when uninformative."""
    a = f.get(s["site"])
    return 1 if a == s["minor"] else 0 if a == s["major"] else None


def _pairs(vec: list[list[int | None]], i: int, j: int) -> list[tuple[int, int]]:
    out = []
    for row in vec:
        x, y = row[i], row[j]
        if x is not None and y is not None:
            out.append((x, y))
    return out


def _components(adj: dict[int, dict[int, int]]) -> list[dict[int, int]]:
    """Connected components, each as {site index: orientation relative to its first site}.

    Components containing a frustrated sign cycle (an odd number of negative edges, so two
    paths assign opposite orientations to a site) are omitted to fail closed rather than
    orienting reads arbitrarily by BFS traversal order.
    """
    seen: set[int] = set()
    comps = []
    for start in adj:
        if start in seen:
            continue
        ori, queue = {start: 1}, deque([start])
        seen.add(start)
        consistent = True
        while queue:
            k = queue.popleft()
            for m, sign in adj[k].items():
                expected = ori[k] * sign
                if m not in seen:
                    seen.add(m)
                    ori[m] = expected
                    queue.append(m)
                elif ori[m] != expected:
                    consistent = False
        if consistent:
            comps.append(ori)
    return comps


def _linked(
    feats: list[dict[Site, Any]],
    sites: list[dict[str, Any]],
    meta: Meta,
    settings: HybridSettings,
) -> dict[int, int]:
    """Component of phi-linked sites with the most events, oriented to its top site.

    Returns {site index: +1 or -1}; -1 means the site's minor allele travels with the
    reference site's major allele, so its indicator is flipped before voting.
    """
    vec = [[_indicator(f, s) for s in sites] for f in feats]
    adj: dict[int, dict[int, int]] = {i: {} for i in range(len(sites))}
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            pairs = _pairs(vec, i, j)
            if len(pairs) < settings.phase_min_pair_reads:
                continue
            phi = _signed_phi(pairs)
            if abs(phi) >= settings.link_phi_min:
                adj[i][j] = adj[j][i] = -1 if phi < 0 else 1
    best: dict[int, int] = {}
    best_score: tuple[int, int, float, int] = (0, 0, -1.0, 0)
    for comp in _components(adj):
        comp_sites = [sites[k] for k in comp]
        n_events = len(events(comp_sites, meta))
        has_flank = int(any(s["site"][0] in FLANK_KINDS for s in comp_sites))
        balance = max(s["af"] * (1 - s["af"]) for s in comp_sites)
        score = (n_events, has_flank, balance, -min(comp))
        if score > best_score:
            best, best_score = comp, score
    if not best:
        return {}
    ref = max(best, key=lambda k: (sites[k]["af"] * (1 - sites[k]["af"]), -k))
    return {k: o * best[ref] for k, o in best.items()}


def _majority(votes: list[int]) -> int | None:
    """1 or 0 by strict majority; None when empty or tied."""
    ones = sum(votes)
    zeros = len(votes) - ones
    return None if ones == zeros else int(ones > zeros)


def _vote(
    f: dict[Site, Any], evs: list[list[int]], sites: list[dict[str, Any]], ori: list[int]
) -> int | None:
    """Group of one read: majority over events of each event's oriented site majority."""
    event_votes = []
    for ev in evs:
        known = []
        for k in ev:
            ind = _indicator(f, sites[k])
            if ind is not None:
                known.append(ind if ori[k] > 0 else 1 - ind)
        vote = _majority(known)
        if vote is not None:
            event_votes.append(vote)
    return _majority(event_votes)


def _attach_site_counts(
    entries: list[dict[str, Any]],
    obs: Sequence[dict[Site, Any]],
    strands: list[str],
    *,
    impure: Sequence[dict[Site, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Attach exact ``plus_reads``, ``minus_reads``, ``minor_reads``, and ``n`` to entries."""
    for entry in entries:
        site = entry["site"]
        minor = entry["minor"]
        src = impure if impure is not None and entry.get("observation") == "in_run" else obs
        plus = sum(
            1 for row, st in zip(src, strands, strict=True) if st == "+" and row.get(site) == minor
        )
        minus = sum(
            1 for row, st in zip(src, strands, strict=True) if st == "-" and row.get(site) == minor
        )
        entry["plus_reads"] = plus
        entry["minus_reads"] = minus
        entry["minor_reads"] = sum(1 for row in src if row.get(site) == minor)
        entry.setdefault("n", sum(1 for row in src if site in row))
    return entries


def _single_flank_split_ok(
    t: _SiteTable, linked: list[dict[str, Any]], evs: list[list[int]], settings: HybridSettings
) -> bool:
    """True when the sole event is a high-confidence, strand-supported flanking SNP."""
    if len(evs) != 1 or not linked or not all(s["site"][0] in FLANK_KINDS for s in linked):
        return False
    top = top_site(linked)
    site = top["site"]
    n = int(top.get("n", 0))
    minor_reads = int(top.get("minor_reads", 0))
    if n <= 0 or minor_reads < settings.phase_min_minor_reads:
        return False
    if binom_upper_tail(minor_reads, n, _SINGLE_FLANK_NOISE_RATE) > _SINGLE_FLANK_ALPHA:
        return False
    cov_p = sum(1 for f, st in zip(t.feats, t.strands, strict=True) if st == "+" and site in f)
    cov_m = sum(1 for f, st in zip(t.feats, t.strands, strict=True) if st == "-" and site in f)
    if cov_p >= _SINGLE_FLANK_MIN_STRAND_COV and cov_m >= _SINGLE_FLANK_MIN_STRAND_COV:
        return int(top.get("plus_reads", 0)) >= 1 and int(top.get("minus_reads", 0)) >= 1
    return True


def split_by_linked_sites(
    cons: str,
    members: list[SpanRead],
    settings: HybridSettings,
    rng: random.Random,
    *,
    quality_filter: bool = False,
    single_event_quality: bool = False,
    insertions: KnownEventSites | None = None,
    single_peak_tiers: bool = True,
    threads: int = 1,
    flank_anchors: bool = True,
    repeat_dict: RepeatDictionary | None = None,
) -> PhaseResult:
    """Return one group (no split) unless >= min_linked_sites linked events support two.

    Sites are found on at most ``phase_max_site_reads`` members (sampled with ``rng``);
    every member is then placed by its oriented event votes. Members with no informative
    event or a tied vote go to ``unassigned``.

    With ``quality_filter`` (the caller sets it for a peak of a two-peak model only), a
    peak left unsplit is re-examined without the candidate sites explained by a
    low-accuracy read subset (``phase_quality.quality_sites``; a site adding one of the
    dictionary event signatures ``insertions`` is never dropped), and that result is used
    when it also leaves the peak as one group. A linked split is never undone and no
    split is created, so the members of every group, and hence every allele consensus,
    are the same as without the filter; only the unsplit peak's basis can change.

    With ``single_event_quality`` (Task 15k; the caller sets it for a single-peak
    model only), a peak left ``unconfirmed_single_site`` by more than one event is
    re-examined without the sites the same test explains. When the sites kept form
    exactly one event, that unconfirmed result is attached as ``quality_single_event``
    (with the dropped sites in its ``quality_associated``); the returned result itself
    is unchanged, so the caller decides whether a single-event split is made on it.
    """
    cap = settings.phase_max_site_reads
    if len(members) <= cap:
        sample = members
    else:
        sample = rng.sample(sorted(members, key=lambda m: (m.name, m.seq)), cap)
    has_flanks = flank_anchors and any(
        getattr(m, "left_flank", "") or getattr(m, "right_flank", "") for m in sample
    )
    flank_refs: tuple[str, str] | None = None
    if has_flanks:
        if repeat_dict is not None:
            max_l = max((len(getattr(m, "left_flank", "") or "") for m in members), default=0)
            max_r = max((len(getattr(m, "right_flank", "") or "") for m in members), default=0)
            ref_l = repeat_dict.flanking_left[-max(80, max_l + 16) :] if max_l else ""
            ref_r = repeat_dict.flanking_right[: max(80, max_r + 16)] if max_r else ""
            flank_refs = flank_references(sample, ref_l, ref_r)
        else:
            flank_refs = flank_references(sample)
    clean: Clean = []
    impure: Clean = []
    flank_quals: list[dict[Site, int]] = []
    counts: dict[Site, Counter[Any]] = {}
    feats, meta = features(
        cons,
        [m.seq for m in sample],
        settings,
        clean=clean,
        impure=impure,
        counts_out=counts,
        threads=threads,
        span_reads=sample,
        flank_anchors=flank_anchors,
        flank_refs=flank_refs,
        flank_quals=flank_quals,
    )
    strands = [m.strand for m in sample]
    sites = _attach_site_counts(
        candidates(feats, strands, meta, settings, counts=counts, flank_quals=flank_quals),
        feats,
        strands,
    )
    known = insertions or KnownEventSites()
    table = _SiteTable(
        cons,
        members,
        sample,
        feats,
        meta,
        strands,
        known,
        clean,
        impure,
        counts,
        single_peak_tiers,
        threads=threads,
        flank_anchors=flank_anchors,
        flank_refs=flank_refs,
    )
    result = _split(table, sites, settings)
    if single_event_quality and result.basis == UNCONFIRMED_SINGLE_SITE:
        result.quality_single_event = _single_event_alternative(table, sites, settings)
    if not quality_filter or len(result.groups) > 1:
        return result
    kept, dropped = table.quality(sites, settings)
    if not dropped:
        return result
    filtered = _split(table, kept, settings)
    if len(filtered.groups) > 1:
        return result
    filtered.quality_associated = dropped
    return filtered


@dataclass
class _SiteTable:
    """The phase site table of one peak: its members, the sampled reads and their sites."""

    cons: str
    members: list[SpanRead]
    sample: list[SpanRead]
    feats: list[dict[Site, Any]]
    meta: Meta
    strands: list[str]
    insertions: KnownEventSites
    clean: Clean
    impure: Clean
    counts: dict[Site, Counter[Any]]
    single_peak_tiers: bool = True
    threads: int = 1
    flank_anchors: bool = True
    flank_refs: tuple[str, str] | None = None

    def tier_reads(self, settings: HybridSettings) -> tuple[Clean, list[str], Clean]:
        """(clean run observations, strands, impure run observations) for the tier.

        The run-minority tier (Task 15l) uses at most ``phase_run_minor_max_reads``
        members: the site table's own sample when it already holds that many (or every
        member), else a fresh sample drawn with ``random.Random(settings.seed)``,
        independent of the site table.
        """
        cap = settings.phase_run_minor_max_reads
        if len(self.sample) >= min(cap, len(self.members)):
            return self.clean[:cap], self.strands[:cap], self.impure[:cap]
        ordered = sorted(self.members, key=lambda m: (m.name, m.seq))
        reads = random.Random(settings.seed).sample(ordered, min(cap, len(ordered)))
        cached = {
            m.seq: (c, i) for m, c, i in zip(self.sample, self.clean, self.impure, strict=True)
        }
        missing = list(dict.fromkeys(m.seq for m in reads if m.seq not in cached))
        if missing:
            m_clean, m_impure = run_observations(self.cons, missing, settings, threads=self.threads)
            for seq, c_row, i_row in zip(missing, m_clean, m_impure, strict=True):
                cached[seq] = (c_row, i_row)
        clean = [cached[m.seq][0] for m in reads]
        impure = [cached[m.seq][1] for m in reads]
        return clean, [m.strand for m in reads], impure

    def quality(
        self, sites: list[dict[str, Any]], settings: HybridSettings
    ) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
        """``phase_quality.quality_sites`` on this table's sampled reads."""
        quals = [m.mean_q for m in self.sample]
        return quality_sites(
            sites, self.feats, quals, settings, meta=self.meta, insertions=self.insertions
        )

    def guard_only(
        self, sites: list[dict[str, Any]], settings: HybridSettings
    ) -> list[dict[str, Any]]:
        """``phase_quality.guarded_but_explained`` on this table's sampled reads."""
        quals = [m.mean_q for m in self.sample]
        return guarded_but_explained(
            sites, self.feats, quals, settings, meta=self.meta, insertions=self.insertions
        )


def _single_event_alternative(
    t: _SiteTable, sites: list[dict[str, Any]], settings: HybridSettings
) -> PhaseResult | None:
    """The unconfirmed one-event result without low-accuracy sites, or None.

    Only for a peak whose candidate sites form more than one event: the sites the
    15j test explains (``phase_quality.quality_sites``) are dropped, and the result
    is offered only when the sites kept form exactly one event, and never when a kept
    site is protected only by the known-event guard although poor reads explain it
    (fail closed: that event may be an artefact sharing a template's signature).
    """
    if len(events(sites, t.meta)) == 1:
        return None  # one event already: the ordinary single-event split applies
    kept, dropped = t.quality(sites, settings)
    if not dropped or len(events(kept, t.meta)) != 1:
        return None
    if t.guard_only(kept, settings):
        return None
    alternative = _split(t, kept, settings)
    if alternative.basis != UNCONFIRMED_SINGLE_SITE:
        return None
    alternative.quality_associated = dropped
    return alternative


def _tier(t: _SiteTable, settings: HybridSettings) -> list[dict[str, Any]]:
    """The run-minority tier's sites (``run_minor.run_minor_sites``) of an unsplit peak."""
    clean, strands, impure = t.tier_reads(settings)
    sites = run_minor_sites(clean, strands, t.meta, settings, t.insertions, impure=impure)
    return _attach_site_counts(sites, clean, strands, impure=impure)


def _split(t: _SiteTable, sites: list[dict[str, Any]], settings: HybridSettings) -> PhaseResult:
    """The phase result of one peak from its candidate ``sites`` (see split_by_linked_sites)."""
    members, feats, meta = t.members, t.feats, t.meta
    if not sites:
        return PhaseResult(
            [members],
            "none",
            run_excess=(
                _attach_site_counts(
                    run_excess_sites(feats, meta, settings, counts=t.counts), feats, t.strands
                )
                if t.single_peak_tiers
                else []
            ),
            strand_biased=(
                _attach_site_counts(
                    strand_biased_sites(feats, t.strands, meta, settings, counts=t.counts),
                    feats,
                    t.strands,
                )
                if t.single_peak_tiers
                else []
            ),
            run_minor=_tier(t, settings),
        )
    ori = _linked(feats, sites, meta, settings) if len(sites) > 1 else {0: 1}
    order = sorted(ori)
    linked = [sites[k] for k in order]
    evs = events(linked, meta)
    if len(evs) < settings.min_linked_sites and not _single_flank_split_ok(
        t, linked, evs, settings
    ):
        return PhaseResult([members], UNCONFIRMED_SINGLE_SITE, sites, candidate=top_site(sites))
    orient = [ori[k] for k in order]
    wanted = {s["site"] for s in linked}
    all_feats = (
        feats
        if t.sample is members
        else selected_features(
            t.cons,
            [m.seq for m in members],
            wanted,
            settings,
            threads=t.threads,
            span_reads=members,
            flank_anchors=t.flank_anchors,
            flank_refs=t.flank_refs,
        )
    )
    groups: list[list[SpanRead]] = [[], []]
    unassigned: list[SpanRead] = []
    for m, f in zip(members, all_feats, strict=True):
        vote = _vote(f, evs, linked, orient)
        (unassigned if vote is None else groups[vote]).append(m)
    if min(len(g) for g in groups) < settings.het_min_group * len(members):
        return PhaseResult([members], "unconfirmed_group_size", linked, candidate=top_site(linked))
    return PhaseResult(groups, "linked_sites", linked, unassigned=unassigned)


def site_repeat(kind: str, pos: int, unit_bp: int) -> int:
    """1-based repeat unit owning ``(kind, pos)`` (3'-boundary insertions belong to the preceding unit)."""
    idx = pos - 1 if kind == "ins" and pos > 0 else pos
    return idx // unit_bp + 1


def quality_site(site: dict[str, Any], unit_bp: int) -> dict[str, Any]:
    """Report record of a site dropped as explained by a low-accuracy read subset."""
    kind, pos = site["site"]
    is_flank = kind in FLANK_KINDS
    record: dict[str, Any] = {
        "repeat": None if is_flank else site_repeat(kind, pos, unit_bp),
        "kind": kind,
        **{
            k: site[k]
            for k in ("major", "minor", "af", "af_high_quality", "quality_p", "af_bound_p")
        },
    }
    if is_flank:
        record["pos"] = pos
    return record


def quality_split_detail(sites: list[dict[str, Any]]) -> str:
    """Selection-detail sentence for a single-event split made after dropping sites."""
    parts: list[str] = []
    for s in sites:
        if s.get("kind") in FLANK_KINDS:
            pos_txt = f" at offset {s['pos']} bp" if s.get("pos") is not None else ""
            parts.append(
                f"{s['kind']}{pos_txt} ({s['major']!r}>{s['minor']!r}, AF {s['af']}, "
                f"high-quality AF {s['af_high_quality']})"
            )
        else:
            parts.append(
                f"repeat {s['repeat']} ({s['kind']} {s['major']!r}>{s['minor']!r}, AF {s['af']}, "
                f"high-quality AF {s['af_high_quality']})"
            )
    named = "; ".join(parts)
    return (
        " The equal-length peak was split on its single event after dropping site(s) "
        f"explained by low-accuracy reads: {named}; a negative call stays blocked."
    )
