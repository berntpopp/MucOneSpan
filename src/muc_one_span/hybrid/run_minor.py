"""A within-peak homopolymer-run minority above the expected stutter (Task 15l).

A minority haplotype inside a length peak (mosaicism, a third haplotype, a chimera)
that carries a run-length frameshift (dupC: an X unit's C7 run read as C8) at an allele
fraction of 0.15-0.30 stays below every earlier run floor: a candidate site needs
``max(het_af_min, phase_run_bg_multiplier x peer background)`` and the Task 15g safety
tier ``max(het_af_min, phase_run_safety_multiplier x peer background)``, and the 15g
tier applies to single-peak models only. Both compare the raw share of one length with
a fixed multiple of the peers' share, so a minority whose own reads partly stutter back
to the major length never reaches them.

Here each run of an unsplit peak is tested against the stutter it is **expected** to
show. For the run's modal length M (its clean observations) and each other observed
length m, the reads' clean observations (``polish.run_observation``) are explained as a
two-length mixture: per strand, the probability of an observed length under a true M
and under a true m comes from the Task 15f run-length stutter model built from the peer runs
of the same base in this peak (leave-one-out; ``stutter.nearest_profile`` measures,
extrapolates or shifts, and ``stutter.event_profile`` applies the identifiability guard to
m). With ``hp_stutter_model = "shift"`` the pre-15f model is used instead: the major
length's own peer profile, moved by m - M for the minor. The weight of m is the
stutter-deconvolved minority share; its one-sided lower confidence bound at
``phase_run_minor_alpha`` (``run_strand.share_lower_bound``) must reach
``phase_run_minor_min_share``. A wild-type run whose stutter matches its peers has a weight
near 0 however often the stuttered length is seen. Clean observations drop reads whose
bounding base changed, so a neighbouring substitution (``CCCCCC[A]AG`` read as
``CCCCCCCAG``) is not a +1.

**Within-run events.** insG, insG_pos58 and delinsAT put another base inside an X
unit's C7 run, so a carrier read never observes that run cleanly and the clean test
cannot see such a minority. The site table reads a carrier as the run shortened to its
longest stretch (C7 -> C6, C5 or C4), the template's run signature (``known_events``).
With ``phase_run_minor_in_run``, each run's bounded observations (both bounding bases
kept; ``features(impure=...)`` holds the impure ones) are also tested for every
signature length m of the run's (base, modal length): per strand, a read shows m inside
the run with probability b at the wild type (the rate at the peer runs of the same base
and length, leave-one-out, with ``hp_background_pseudocount``) and c at a carrier (the
Task 15f stutter probability that a run of length m reads m). The weight of the carrier
component and its one-sided bound are computed as above against the same floor.

A run that passes is only ever a reason to block a negative call (INCONCLUSIVE with the
located site); it never splits a peak and never creates or supports an event.

Every tunable is a validated ``HybridSettings`` field taken from ``settings``.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Any

from muc_one_span.hybrid.evidence import event_allele_fraction_weighted
from muc_one_span.hybrid.known_events import KnownEventSites, is_known_event_site
from muc_one_span.hybrid.phase_sites import AF_DECIMALS, Meta, Site
from muc_one_span.hybrid.run_strand import share_lower_bound_weighted
from muc_one_span.hybrid.stutter import (
    event_profile,
    nearest_profile,
    shift,
    smooth,
)
from muc_one_span.settings import HybridSettings

Clean = list[dict[Site, int]]
# Observation kinds of a tier site (report labels): a clean run length, or a bounded
# but impure run whose longest stretch is a known-event signature.
CLEAN, IN_RUN = "clean", "in_run"
# An observation shows the signature length inside the run or not (structural).
SIGNATURE_OUTCOMES = 2
_EMPTY_COUNTER: Counter[int] = Counter()


def clean_meta(clean: Clean, meta: Meta) -> Meta:
    """Run sites keyed to their modal clean-observed length (draft length if unobserved)."""
    counts: defaultdict[Site, Counter[int]] = defaultdict(Counter)
    for obs in clean:
        for site, k in obs.items():
            counts[site][k] += 1
    return {
        site: (base, counts[site].most_common(1)[0][0] if site in counts else length)
        for site, (base, length) in meta.items()
    }


class _Peers:
    """Per-strand clean observations of every run, grouped by (base, modal length)."""

    def __init__(self, clean: Clean, strands: list[str], meta: Meta) -> None:
        self.meta = meta
        self.site: dict[Site, dict[str, Counter[int]]] = {}
        for obs, strand in zip(clean, strands, strict=True):
            for site, k in obs.items():
                per = self.site.get(site)
                if per is None:
                    per = {}
                    self.site[site] = per
                c = per.get(strand)
                if c is None:
                    c = Counter()
                    per[strand] = c
                c[k] += 1
        self.cls: defaultdict[tuple[str, int], list[Site]] = defaultdict(list)
        self.cls_totals: dict[tuple[str, int, str], Counter[int]] = {}
        self.cls_n: dict[tuple[str, int], int] = {}
        for site, key in meta.items():
            self.cls[key].append(site)
            base, length = key
            for strand, c in self.site.get(site, {}).items():
                tkey = (base, length, strand)
                tot = self.cls_totals.get(tkey)
                if tot is None:
                    tot = Counter()
                    self.cls_totals[tkey] = tot
                tot.update(c)
        for key, runs in self.cls.items():
            self.cls_n[key] = len(runs)

    def counter(
        self, base: str, length: int, strand: str, exclude: Site
    ) -> tuple[int, Counter[int]]:
        """(peer runs, their observations on ``strand``) of base x length, without ``exclude``."""
        key = (base, length)
        n_runs = self.cls_n.get(key, 0)
        if n_runs == 0:
            return 0, _EMPTY_COUNTER
        total = self.cls_totals.get((base, length, strand))
        if self.meta.get(exclude) == key:
            n_runs -= 1
            if total is None:
                return n_runs, _EMPTY_COUNTER
            excl = self.site.get(exclude, {}).get(strand)
            if not excl:
                return n_runs, total
            return n_runs, total - excl
        return n_runs, total if total is not None else _EMPTY_COUNTER


def _capped(counter: Counter[int], s: HybridSettings) -> Counter[int]:
    cap = s.hp_max_run_len
    out: Counter[int] = Counter()
    for k, n in counter.items():
        out[k if k < cap else cap] += n
    return out


_CANONICAL_EXTRAP_MAX_LEN = 8
_LONG_MODAL_MIN_STRAND = 10
_LONG_MODAL_PEER_MIN_LEN = 5
_LONG_MODAL_MIN_PEER_OBS = 20
_LONG_MODAL_PURITY_DIFF = 0.10


def _profiles(
    peers: _Peers, site: Site, major: int, minor: int, strand: str, s: HybridSettings
) -> tuple[list[float], list[float]]:
    """(minor, major) stutter profiles on one strand from the peers of ``site``."""
    base = peers.meta[site][0]
    memo: dict[int, list[float] | None] = {}

    def measured(length: int) -> list[float] | None:
        if length in memo:
            return memo[length]
        n_runs, c = peers.counter(base, length, strand, site)
        if n_runs < s.hp_stutter_min_class_runs or sum(c.values()) < s.hp_stutter_min_class_reads:
            memo[length] = None
        else:
            memo[length] = smooth(_capped(c, s), s)
        return memo[length]

    raw = smooth(_capped(peers.counter(base, major, strand, site)[1], s), s)
    if s.hp_stutter_model == "shift":
        # The pre-15f model (rule 4): the major length's own peers, moved to the minor.
        return shift(raw, minor - major), raw
    # Prevent multi-step geometric extrapolation collapse on isolated unmeasured long runs
    # (e.g. benign C10/C13 vs C7 peers) without blinding canonical <=8 runs or lengthening events.
    if major > _CANONICAL_EXTRAP_MAX_LEN and measured(major) is None:
        measured_lens = [ln for ln in range(2, s.hp_max_run_len + 1) if measured(ln) is not None]
        if measured_lens and major > max(measured_lens) + 1:
            nearest = min(measured_lens, key=lambda ln: (abs(ln - major), ln))
            base_prof = measured(nearest)
            assert base_prof is not None
            major_profile = shift(base_prof, major - nearest)
            return shift(major_profile, minor - major), major_profile
    major_profile = nearest_profile(measured, major, s) or raw
    return event_profile(measured, major_profile, minor, major, s), major_profile


def _mixture_buckets(
    peers: _Peers,
    site: Site,
    alleles: tuple[int, int],
    s: HybridSettings,
) -> list[tuple[tuple[float, float], int]]:
    """Weighted ``((P(obs | minor), P(obs | major)), count)`` buckets for ``site``."""
    major, minor = alleles
    per = peers.site.get(site)
    if not per:
        return []
    buckets: defaultdict[tuple[float, float], int] = defaultdict(int)
    cap = s.hp_max_run_len
    for strand, counter in per.items():
        p_minor, p_major = _profiles(peers, site, major, minor, strand, s)
        for k, count in counter.items():
            i = k if k < cap else cap
            buckets[(p_minor[i], p_major[i])] += count
    return list(buckets.items())


def _test(
    peers: _Peers,
    site: Site,
    alleles: tuple[int, int],
    s: HybridSettings,
) -> tuple[float, float]:
    """(stutter-deconvolved minor share, its one-sided lower confidence bound)."""
    return _bound(_mixture_buckets(peers, site, alleles, s), s)


class _InRun:
    """Per-strand bounded observations and impure lengths of every run (``features``)."""

    def __init__(self, clean: Clean, impure: Clean, strands: list[str]) -> None:
        self.bounded: defaultdict[Site, Counter[str]] = defaultdict(Counter)
        self.lengths: dict[Site, dict[str, Counter[int]]] = {}
        for c, i, strand in zip(clean, impure, strands, strict=True):
            for site in c:
                self.bounded[site][strand] += 1
            for site, k in i.items():
                if site not in c:
                    self.bounded[site][strand] += 1
                per = self.lengths.get(site)
                if per is None:
                    per = {}
                    self.lengths[site] = per
                cnt = per.get(strand)
                if cnt is None:
                    cnt = Counter()
                    per[strand] = cnt
                cnt[k] += 1

    def rate(self, runs: list[Site], strand: str, length: int, s: HybridSettings) -> float:
        """Smoothed share of ``runs``' bounded observations impure at ``length``."""
        n = 0
        k = 0
        for p in runs:
            bc = self.bounded.get(p)
            if bc:
                n += bc.get(strand, 0)
            per = self.lengths.get(p)
            if per:
                lc = per.get(strand)
                if lc:
                    k += lc.get(length, 0)
        pseudo = s.hp_background_pseudocount
        return (k + pseudo) / (n + SIGNATURE_OUTCOMES * pseudo)


def _in_run_buckets(
    peers: _Peers,
    tally: _InRun,
    site: Site,
    alleles: tuple[int, int],
    s: HybridSettings,
) -> list[tuple[tuple[float, float], int]]:
    """Weighted ``((P(obs | carrier), P(obs | wild type)), count)`` buckets for ``site``."""
    major, minor = alleles
    base = peers.meta[site][0]
    others = [p for p, (b, _n) in peers.meta.items() if p != site and b == base]
    runs = [p for p in others if peers.meta[p][1] == major] or others
    bounded_per_strand = tally.bounded.get(site)
    if not bounded_per_strand:
        return []
    lengths_per_strand = tally.lengths.get(site, {})
    buckets: defaultdict[tuple[float, float], int] = defaultdict(int)
    cap = s.hp_max_run_len
    for strand, n_bounded in bounded_per_strand.items():
        if n_bounded <= 0:
            continue
        carrier = _profiles(peers, site, major, minor, strand, s)[0]
        p_carrier = carrier[minor if minor < cap else cap]
        p_wild = tally.rate(runs, strand, minor, s)
        n_shows = lengths_per_strand.get(strand, _EMPTY_COUNTER).get(minor, 0)
        if n_shows:
            buckets[(p_carrier, p_wild)] += n_shows
        n_other = n_bounded - n_shows
        if n_other:
            buckets[(1.0 - p_carrier, 1.0 - p_wild)] += n_other
    return list(buckets.items())


def _bound(
    buckets: list[tuple[tuple[float, float], int]], s: HybridSettings
) -> tuple[float, float]:
    """(mixture weight, its one-sided lower bound); 0 bound when the weight is below the floor."""
    share = event_allele_fraction_weighted(buckets)
    if share < s.phase_run_minor_min_share:
        return share, 0.0  # the bound lies below the share: it cannot pass
    return share, share_lower_bound_weighted(buckets, s.phase_run_minor_alpha)


def _in_run_sites(
    peers: _Peers,
    observed: tuple[Clean, Clean, list[str]],
    settings: HybridSettings,
    known: KnownEventSites,
) -> dict[Site, tuple[float, dict[str, Any]]]:
    """Per run site, its best within-run known-event minority as ``(raw_bound, entry)``."""
    tally = _InRun(*observed)
    out: dict[Site, tuple[float, dict[str, Any]]] = {}
    for site, per in tally.lengths.items():
        base, major = peers.meta[site]
        c: Counter[int] = Counter()
        for counter in per.values():
            c.update(counter)
        n = sum(tally.bounded[site].values())
        for minor, n_minor in c.items():
            if minor == major or n_minor < settings.phase_min_minor_reads:
                continue
            if (base, major, minor) not in known.runs:
                continue
            buckets = _in_run_buckets(peers, tally, site, (major, minor), settings)
            share, bound = _bound(buckets, settings)
            best = out.get(site)
            if bound >= settings.phase_run_minor_min_share and (best is None or bound > best[0]):
                out[site] = (
                    bound,
                    _entry(site, major, minor, (n_minor, n), (share, bound), IN_RUN),
                )
    return out


def _entry(
    site: Site,
    major: int,
    minor: int,
    counts: tuple[int, int],
    bound: tuple[float, float],
    observation: str,
) -> dict[str, Any]:
    """A tier site record (``counts``: minor reads, reads; ``bound``: share, its bound)."""
    return {
        "site": site,
        "major": major,
        "minor": minor,
        "af": round(counts[0] / counts[1], AF_DECIMALS),
        "n": counts[1],
        "share": round(bound[0], AF_DECIMALS),
        "share_lower_bound": round(bound[1], AF_DECIMALS),
        "observation": observation,
    }


def length_aware_share_bound(
    observed: Clean,
    strands: list[str],
    meta: Meta,
    site: Site,
    alleles: tuple[int, int],
    alpha: float,
    s: HybridSettings,
) -> float | None:
    """Lower confidence bound (``alpha``) of the share of a run site's minor length.

    ``observed`` holds each read's run lengths by run site and ``alleles`` is (major,
    minor) length. Each length is convolved with its own Task 15f stutter profile from
    the peer runs of the same base (the tier's model; the single-event gate passes
    the site table's run lengths). None when the minor length is observed in fewer
    than ``phase_min_minor_reads`` reads.
    """
    if sum(o.get(site) == alleles[1] for o in observed) < s.phase_min_minor_reads:
        return None
    peers = _Peers(observed, strands, clean_meta(observed, meta))
    return share_lower_bound_weighted(_mixture_buckets(peers, site, alleles, s), alpha)


def _cleaner_strand_long_major(peers: _Peers, site: Site, base: str, major: int) -> int:
    """Resolve an isolated long (>8) run's major length via the cleaner strand's median."""
    from muc_one_span.hybrid.polish import _median_run_length

    per = peers.site.get(site, {})
    cp, cm = per.get("+"), per.get("-")
    if (
        not cp
        or not cm
        or sum(cp.values()) < _LONG_MODAL_MIN_STRAND
        or sum(cm.values()) < _LONG_MODAL_MIN_STRAND
    ):
        return major
    mp_tot = lp_tot = mm_tot = lm_tot = 0
    for (b, ln), n_runs in peers.cls_n.items():
        if b != base or ln < _LONG_MODAL_PEER_MIN_LEN or n_runs <= 0:
            continue
        _, pc = peers.counter(b, ln, "+", site)
        _, mc = peers.counter(b, ln, "-", site)
        if pc:
            mp_tot += pc.most_common(1)[0][1]
            lp_tot += sum(pc.values())
        if mc:
            mm_tot += mc.most_common(1)[0][1]
            lm_tot += sum(mc.values())
    if lp_tot < _LONG_MODAL_MIN_PEER_OBS or lm_tot < _LONG_MODAL_MIN_PEER_OBS:
        return major
    pur_p, pur_m = mp_tot / lp_tot, mm_tot / lm_tot
    if pur_p - pur_m >= _LONG_MODAL_PURITY_DIFF:
        return _median_run_length(list(cp.elements()), major)
    if pur_m - pur_p >= _LONG_MODAL_PURITY_DIFF:
        return _median_run_length(list(cm.elements()), major)
    return major


def run_minor_sites(
    clean: Clean,
    strands: list[str],
    meta: Meta,
    settings: HybridSettings,
    known: KnownEventSites,
    *,
    impure: Clean | None = None,
) -> list[dict[str, Any]]:
    """Run sites whose minority length is significantly above the expected stutter.

    ``clean`` holds the peak's per-read clean run observations (``features(clean=...)``)
    and ``meta`` the site table's runs. For each run and each other observed length
    with at least ``phase_min_minor_reads`` reads within ``phase_run_bg_window`` bases
    of the modal length, the lower confidence bound of the deconvolved share must
    reach ``phase_run_minor_min_share``; with ``phase_run_minor_scope =
    "known_events"`` only lengths that make the change a dictionary template's
    site-table signature (``known_events``) are tested. With ``impure`` (the reads'
    bounded but impure run lengths, aligned with ``clean``) and
    ``phase_run_minor_in_run``, each run's known-event signature lengths are also tested
    inside the run (module docstring). Largest bound first; each run reports its best
    length and the ``observation`` it was found in (``CLEAN`` or ``IN_RUN``).
    """
    if settings.phase_run_minor_scope == "off":
        return []
    modal = clean_meta(clean, meta)
    peers = _Peers(clean, strands, modal)
    found: dict[Site, tuple[float, dict[str, Any]]] = {}
    if impure is not None and settings.phase_run_minor_in_run:
        found = _in_run_sites(peers, (clean, impure, strands), settings, known)
    max_measured: dict[str, int] = {}
    if settings.hp_stutter_model == "length":
        for (base, ln), n_runs in peers.cls_n.items():
            if n_runs < settings.hp_stutter_min_class_runs:
                continue
            if (base not in max_measured or ln > max_measured[base]) and any(
                sum(peers.cls_totals.get((base, ln, st), _EMPTY_COUNTER).values())
                >= settings.hp_stutter_min_class_reads
                for st in ("+", "-")
            ):
                max_measured[base] = ln
    for site, per in peers.site.items():
        base, major = modal[site]
        unmeasured_long = (
            settings.hp_stutter_model == "length"
            and base in max_measured
            and major > max(max_measured[base] + 1, _CANONICAL_EXTRAP_MAX_LEN)
            and peers.counter(base, major, "+", site)[0] < settings.hp_stutter_min_class_runs
        )
        if unmeasured_long:
            major = _cleaner_strand_long_major(peers, site, base, major)
        c: Counter[int] = Counter()
        for counter in per.values():
            c.update(counter)
        best: tuple[float, float, int] | None = None
        for minor, n in c.items():
            if minor == major or n < settings.phase_min_minor_reads:
                continue
            # Suppress only unmodelable multi-step shortening stutter on isolated >8 runs;
            # never skip canonical <=8 runs or lengthening minorities (e.g. C10->C11 insCCCC).
            if unmeasured_long and minor < major:
                continue
            if abs(minor - major) > settings.phase_run_bg_window:
                continue
            candidate = {"site": site, "major": major, "minor": minor}
            if settings.phase_run_minor_scope == "known_events" and not is_known_event_site(
                candidate, modal, known
            ):
                continue
            share, bound = _test(peers, site, (major, minor), settings)
            if bound >= settings.phase_run_minor_min_share and (best is None or bound > best[1]):
                best = (share, bound, minor)
        existing_bound = found[site][0] if site in found else 0.0
        if best is None or best[1] <= existing_bound:
            continue
        counts = (c[best[2]], sum(c.values()))
        found[site] = (best[1], _entry(site, major, best[2], counts, best[:2], CLEAN))
    return [
        entry
        for _raw, entry in sorted(found.values(), key=lambda item: (-item[0], item[1]["site"]))
    ]
