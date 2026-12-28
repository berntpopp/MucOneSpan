"""S8/S10: residual heterogeneity QC and per-event read-level support.

Producer contract for ``read_support.status == "supported"`` (consumed unchanged by
``clinical_gates.mutation_supported``); every threshold is a ``HybridSettings`` field:

* Homopolymer event (dictionary template = single-base indel inside a consensus run
  ``>= hp_event_min_run``): ``n >= hp_min_reads``, stutter-aware LLR ``>= hp_llr_min``,
  alt fraction ``>= hp_min_alt_frac``, the no-event share of the maximum-likelihood
  event/no-event stutter mixture (each allele convolved with the stutter profile of
  its own run length, ``stutter.allele_profiles``, Task 15f)
  ``<= event_max_alternative_frac`` (else
  ``discordant``), and no strand with ``>= hp_min_strand_reads`` reads has a negative
  strand LLR (else ``discordant``). A strand with zero reads never fails the event.
  Only reads that keep both consensus bases bounding the run, with nothing but the
  run's base between them, observe its length; any other read is ``other`` (never
  support). The counts are sides, not exact lengths: ``alt`` is every observing read
  at the event run length or further from the no-event length, ``ref`` every other
  observing read (stutter included); the status uses the stutter-aware LLR and mixture
  share, never ``ref``.
* Other events: per-read edit-distance competition over the event unit extended by
  ``event_context_units`` repeat units on each side, between the event allele (the
  consensus) and the best alternative, which is the no-event allele (the unit reverted
  to its dictionary parent) or the read-derived allele (the polish-rule pileup
  consensus of the reads that do not favour the event). A tie is ``other``.
  ``n >= event_min_reads``, ``alt / n >= event_min_alt_frac`` and ``alt > ref``, and the
  alternative share ``ref / n <= event_max_alternative_frac`` (else ``discordant``).
* ``n`` below ``hp_min_reads`` (homopolymer) or ``event_min_reads`` (competition) is
  ``insufficient_depth``: blocked, never negative.
* A mutation whose repeat unit or parent type cannot be located is ``not_localized``.

Only values in ``clinical_gates.READ_SUPPORT_STATUSES`` are emitted.
"""

from __future__ import annotations

import math
import random
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from typing import Any

from muc_one_span.config import RepeatDictionary
from muc_one_span.hybrid.align import (
    Columns,
    collect_run_support_slices,
    edit_distance,
    global_columns,
    iter_projected_reads,
)
from muc_one_span.hybrid.polish import _runs, extract_run_obs, polish
from muc_one_span.hybrid.stutter import (
    MIN_RUN,
    allele_profiles_from_counts,
    class_counts,
)
from muc_one_span.hybrid.stutter import STRANDS as STRANDS
from muc_one_span.hybrid.stutter import Profile as Profile
from muc_one_span.hybrid.stutter import shift as _shift
from muc_one_span.hybrid.stutter import smooth as _smooth
from muc_one_span.settings import HybridSettings

_DEFAULT_GLOBAL_COLUMNS = global_columns

# Display precision of reported fractions (the one hybrid-wide value; engine.py reuses
# it) and of log-likelihood ratios (output format only: every status is decided on the
# unrounded values).
FRACTION_DECIMALS = 3
LLR_DECIMALS = 1
_PARALLEL_PROJ_MIN = 32
_PROJ_CHUNK_SIZE = 64


def residual_sites(
    cons: str,
    reads: list[str],
    af: float,
    *,
    min_run: int,
    precomputed: Mapping[str, Columns] | None = None,
    threads: int = 1,
) -> list[dict[str, Any]]:
    """Consensus columns where one non-consensus base/deletion reaches ``af``.

    Columns inside consensus homopolymer runs ``>= min_run`` are skipped: an indel in
    a run has no unique column, so its per-column frequency is not a mixture signal.
    """
    if not cons or not reads:
        return []
    in_run = {i for s, e, _ in _runs(cons, min_run) for i in range(s, e)}
    active_pos = [pos for pos in range(len(cons)) if pos not in in_run]
    if not active_pos:
        return []
    active_set = set(active_pos)
    counts: list[dict[str | None, int]] = [{} for _ in cons]
    for _idx, proj in iter_projected_reads(
        cons, reads, precomputed or {}, threads, align_fn=global_columns
    ):
        pcols = proj.cols
        if proj.diffs is not None:
            for pos in proj.diffs:
                if pos in active_set and (b := pcols[pos]) != cons[pos]:
                    c = counts[pos]
                    c[b] = c.get(b, 0) + 1
        else:
            for pos in active_pos:
                if (b := pcols[pos]) != cons[pos]:
                    c = counts[pos]
                    c[b] = c.get(b, 0) + 1
    tot = len(reads)
    out = []
    for pos in active_pos:
        c = counts[pos]
        if not c:
            continue
        ref_b = cons[pos]
        for base, n in sorted(c.items(), key=lambda kv: -kv[1]):
            if n / tot >= af:
                out.append(
                    {
                        "pos": pos,
                        "ref": ref_b,
                        "alt": base,
                        "af": round(n / tot, FRACTION_DECIMALS),
                        "n": tot,
                    }
                )
                break
    return out


def homopolymer_background(
    cons: str,
    reads: list[tuple[str, str, Columns]],
    base: str,
    length: int,
    exclude: int,
    s: HybridSettings,
) -> Profile:
    """Per-strand observed-length profile at consensus runs of ``base`` x ``length``.

    The event run (the one containing ``exclude``) is left out, and so is every read
    that does not observe a run cleanly (``run_observation``); each profile has
    ``hp_max_run_len + 1`` smoothed entries (longer observations are capped).
    """
    _n_runs, per = class_counts(cons, reads, base, length, exclude, s)
    return {strand: _smooth(c, s) for strand, c in per.items()}


def profile_llr(obs: list[tuple[str, int]], event: Profile, no_event: Profile) -> float:
    """log L(event allele) - log L(no-event allele) over (strand, observed length).

    Each allele's probability of an observed length comes from its own per-strand
    profile (``stutter.allele_profiles``). An observation on a strand without both
    profiles carries no information and contributes 0.
    """
    llr = 0.0
    for strand, observed in obs:
        p0, p1 = no_event.get(strand), event.get(strand)
        if not p0 or not p1:
            continue
        k = min(observed, len(p0) - 1)
        llr += math.log(p1[k] / p0[k])
    return llr


def homopolymer_llr(obs: list[tuple[str, int]], background: Profile, shift: int) -> float:
    """``profile_llr`` with the event profile = the background shifted by ``shift``.

    The pre-15f model (``hp_stutter_model = "shift"``): the reference model is the
    strand's background profile and the event model that profile shifted by the
    template's run-length change (+1 for a single-base insertion, -1 for a deletion).
    """
    event = {strand: _shift(p, shift) for strand, p in background.items() if p}
    return profile_llr(obs, event, background)


def homopolymer_event_run(
    mutation: dict[str, Any],
    rd: RepeatDictionary,
    cons: str,
    start: int,
    end: int,
    s: HybridSettings,
) -> tuple[int, int, str, int] | None:
    """(run_start, run_end, base, shift) when the template is a homopolymer event.

    The type comes from the dictionary template (C8.1), never from the consensus: a
    single insert of one base, or a single one-base delete, that lies in a consensus
    run ``>= hp_event_min_run`` inside the unit ``[start, end)``. Runs whose event or
    reference length reaches ``hp_max_run_len`` are not modelled (returns None, so the
    event falls back to parent-vs-template competition).
    """
    template = rd.mutations.get(mutation.get("mutation_name") or "") or {}
    changes = template.get("changes") or []
    if len(changes) != 1:
        return None
    change = changes[0]
    offset = int(change["start"]) - 1  # dictionary coordinates are 1-based
    if change.get("type") == "insert" and len(change.get("sequence", "")) == 1:
        base, shift = str(change["sequence"]).upper(), 1
    elif change.get("type") == "delete" and int(change["end"]) == int(change["start"]):
        parent = rd.repeats.get(mutation.get("closest_type") or "")
        if parent is None or not 0 <= offset < len(parent):
            return None
        base, shift = parent[offset].upper(), -1
    else:
        return None
    pos = start + offset
    # Runs are found in the whole consensus so a run that crosses the unit boundary is
    # measured whole; only runs that intersect the unit and contain the event count.
    for run_start, run_end, b in _runs(cons, s.hp_event_min_run):
        if run_end <= start or run_start >= end:
            continue
        if b == base and run_start <= pos <= run_end:
            if max(run_end - run_start, run_end - run_start - shift) >= s.hp_max_run_len:
                return None
            return run_start, run_end, b, shift
    return None


def hp_status(
    n: int,
    llr: float,
    alt_frac: float,
    strand_llr: dict[str, float],
    strand_n: dict[str, int],
    s: HybridSettings,
    *,
    alternative_frac: float,
) -> str:
    """Status of a homopolymer event (spec §5 thresholds plus strand consistency).

    ``alternative_frac`` is the no-event share of the event/no-event mixture
    (``1 - event_allele_fraction``); above ``event_max_alternative_frac`` the reads are a
    mixture rather than the event allele, so the event is ``discordant``. Zero reads is
    always ``insufficient_depth``, whatever the configured minimum.
    """
    if n <= 0 or n < s.hp_min_reads:
        return "insufficient_depth"
    if llr < s.hp_llr_min or alt_frac < s.hp_min_alt_frac:
        return "not_supported"
    if alternative_frac > s.event_max_alternative_frac:
        return "discordant"
    for strand, count in strand_n.items():
        if count > 0 and count >= s.hp_min_strand_reads and strand_llr.get(strand, 0.0) < 0:
            return "discordant"
    return "supported"


def event_allele_fraction_weighted(buckets: Sequence[tuple[tuple[float, float], int]]) -> float:
    """Maximum-likelihood event weight over weighted unique ``((p1, p0), count)`` buckets."""

    def slope(f: float) -> float:
        total = 0.0
        one_minus_f = 1.0 - f
        for (p1, p0), w in buckets:
            den = f * p1 + one_minus_f * p0
            if den <= 0:  # a read impossible at f (e.g. a column allele at f = 0 or 1)
                return math.inf if p1 > p0 else -math.inf
            total += w * (p1 - p0) / den
        return total

    if not buckets or slope(0.0) <= 0:
        return 0.0
    if slope(1.0) >= 0:
        return 1.0
    lo, hi = 0.0, 1.0
    while True:
        mid = (lo + hi) / 2
        if mid <= lo or mid >= hi:
            return mid
        if slope(mid) > 0:
            lo = mid
        else:
            hi = mid


def event_allele_fraction(obs: list[tuple[float, float]]) -> float:
    """Maximum-likelihood weight of the event allele in an event/no-event read mixture.

    Each observation is ``(p_event, p_no_event)``: the probability of one read's
    observation under each allele. The weight ``f`` maximises
    ``sum(log(f * p_event + (1 - f) * p_no_event))`` on ``[0, 1]``. That log-likelihood
    is concave, so its slope decreases in ``f`` and bisection on the slope's sign finds
    the maximum; the loop ends when the float interval cannot shrink any further (no
    tolerance tunable). No informative observation returns 0.0 (fail closed).
    """
    if not obs:
        return 0.0
    return event_allele_fraction_weighted(list(Counter(obs).items()))


def competition_status(n: int, alt: int, ref: int, s: HybridSettings) -> str:
    """Status of an event-vs-alternative competition event (C8.3); zero reads is blocked.

    ``ref`` counts reads that favour an alternative over the event allele; a share
    ``ref / n`` above ``event_max_alternative_frac`` is ``discordant``.
    """
    if n <= 0 or n < s.event_min_reads:
        return "insufficient_depth"
    if alt / n < s.event_min_alt_frac or alt <= ref:
        return "not_supported"
    if ref / n > s.event_max_alternative_frac:
        return "discordant"
    return "supported"


def _strand_fracs(flags: dict[str, list[bool]]) -> dict[str, float | None]:
    return {
        strand: round(sum(v) / len(v), FRACTION_DECIMALS) if v else None
        for strand, v in flags.items()
    }


def _mixture_obs(
    obs: list[tuple[str, int]], event: Profile, no_event: Profile
) -> list[tuple[float, float]]:
    """(p_event, p_no_event) per observation; a strand without profiles is skipped."""
    out = []
    for strand, observed in obs:
        p0, p1 = no_event.get(strand), event.get(strand)
        if not p0 or not p1:
            continue
        k = min(observed, len(p0) - 1)
        out.append((p1[k], p0[k]))
    return out


def _homopolymer_support_from_obs(
    n: int,
    obs: list[tuple[str, int]],
    event: Profile,
    no_event: Profile,
    run: tuple[int, int, str, int],
    s: HybridSettings,
) -> dict[str, Any]:
    start, end, _base, shift = run
    length = end - start

    def is_alt(k: int) -> bool:
        return k >= length if shift > 0 else k <= length

    alt = sum(1 for _, k in obs if is_alt(k))
    strands = sorted({*STRANDS, *(st for st, _ in obs)})
    strand_obs = {st: [o for o in obs if o[0] == st] for st in strands}
    strand_llr = {st: profile_llr(v, event, no_event) for st, v in strand_obs.items()}
    strand_n = {st: len(v) for st, v in strand_obs.items()}
    llr = profile_llr(obs, event, no_event)
    alt_frac = alt / n if n else 0.0
    alternative_frac = 1.0 - event_allele_fraction(_mixture_obs(obs, event, no_event))
    return {
        "kind": "homopolymer",
        "n": n,
        "alt": alt,
        "ref": len(obs) - alt,
        "other": n - len(obs),
        "alt_frac": round(alt_frac, FRACTION_DECIMALS),
        "alternative_frac": round(alternative_frac, FRACTION_DECIMALS),
        "strand_alt_frac": _strand_fracs(
            {st: [is_alt(k) for _, k in v] for st, v in strand_obs.items()}
        ),
        "llr": round(llr, LLR_DECIMALS),
        "strand_llr": {k: round(v, LLR_DECIMALS) for k, v in strand_llr.items()},
        "status": hp_status(
            n, llr, alt_frac, strand_llr, strand_n, s, alternative_frac=alternative_frac
        ),
    }


def _favours(piece: str, event: str, alternatives: list[str]) -> int:
    """+1 when the read piece is closer to the event allele than to every alternative,
    -1 when an alternative is closer, 0 for a tie (a tie is never support)."""
    d_event = edit_distance(piece, event)
    d_alternative = min(edit_distance(piece, a) for a in alternatives)
    return (d_event < d_alternative) - (d_alternative < d_event)


def _pileup_consensus(template: str, pieces: list[str], s: HybridSettings) -> str:
    return polish(
        template,
        pieces,
        rounds=s.polish_rounds,
        hp_vote=s.hp_vote,
        insertion_majority_frac=s.polish_insertion_majority_frac,
        hp_min_run=s.hp_vote_min_run,
    )[0]


def _competition_support_from_pieces(
    cons: str,
    pieces: list[tuple[str, str]],
    start: int,
    end: int,
    parent: str,
    context_bp: int,
    s: HybridSettings,
) -> dict[str, Any]:
    lo, hi = max(0, start - context_bp), min(len(cons), end + context_bp)
    event = cons[lo:hi]
    no_event = cons[lo:start] + parent + cons[end:hi]
    # Best read-derived alternative: the pileup/homopolymer-vote consensus (the polish
    # stage's own rules and settings) of the reads that do not favour the event over
    # the no-event allele. It is the allele those reads carry even when the consensus
    # error sits outside the unit the classifier blamed (a displaced indel).
    first = [_favours(piece, event, [no_event]) for piece, _ in pieces]
    rest = [piece for (piece, _), vote in zip(pieces, first, strict=True) if vote <= 0 and piece]
    if len(rest) > s.polish_max_reads:
        # Bounded like the allele polish (a fresh seeded sample per event, so the result
        # does not depend on the order in which events are scored; sorted for order invariance).
        rest = random.Random(s.seed).sample(sorted(rest), s.polish_max_reads)
    derived = _pileup_consensus(event, rest, s) if rest else event
    alternatives = [no_event] + ([derived] if derived not in (event, no_event) else [])
    alt = ref = other = 0
    per_strand: dict[str, list[bool]] = {strand: [] for strand in STRANDS}
    for piece, strand in pieces:
        vote = _favours(piece, event, alternatives)
        alt += vote > 0
        ref += vote < 0
        other += vote == 0
        per_strand.setdefault(strand, []).append(vote > 0)
    n = alt + ref + other
    return {
        "kind": "competition",
        "n": n,
        "alt": alt,
        "ref": ref,
        "other": other,
        "alt_frac": round(alt / n if n else 0.0, FRACTION_DECIMALS),
        "alternative_frac": round(ref / n if n else 0.0, FRACTION_DECIMALS),
        "strand_alt_frac": _strand_fracs(per_strand),
        "status": competition_status(n, alt, ref, s),
    }


def _not_localized() -> dict[str, Any]:
    return {
        "kind": "none",
        "n": 0,
        "alt": 0,
        "ref": 0,
        "other": 0,
        "alt_frac": 0.0,
        "alternative_frac": None,
        "strand_alt_frac": dict.fromkeys(STRANDS),
        "status": "not_localized",
    }


def event_read_support(
    cons: str,
    classification: dict[str, Any],
    reads: list[tuple[str, str]],
    rd: RepeatDictionary,
    settings: HybridSettings,
    *,
    precomputed: Mapping[str, Columns] | None = None,
    threads: int = 1,
) -> dict[int, dict[str, Any]]:
    """Read-level support per detected mutation (keyed by its index in the classification).

    ``reads`` are (sequence, strand) pairs of spanning reads assigned to this allele,
    already oriented to the consensus. Reuses ``precomputed`` ``Columns`` where present
    and projects missing reads in bounded-memory chunks across ``threads``.
    """
    mutations = classification.get("mutations_detected", [])
    if not mutations:
        return {}
    repeats = {r.get("index"): r for r in classification.get("repeats", [])}
    context_bp = round(settings.event_context_units * rd.repeat_length_bp)
    results: dict[int, dict[str, Any]] = {}
    hp_specs: dict[int, tuple[int, int, str, int]] = {}
    comp_specs: dict[int, tuple[int, int, str, int, int]] = {}
    for idx, mut in enumerate(mutations):
        rep = repeats.get(mut.get("repeat_index"))
        parent = rd.repeats.get(mut.get("closest_type") or "")
        if rep is None or parent is None:
            results[idx] = _not_localized()
            continue
        start, end = int(rep["start"]), int(rep["end"])
        run = homopolymer_event_run(mut, rd, cons, start, end, settings)
        if run is not None:
            hp_specs[idx] = run
        else:
            lo, hi = max(0, start - context_bp), min(len(cons), end + context_bp)
            comp_specs[idx] = (start, end, parent, lo, hi)
    if not hp_specs and not comp_specs:
        return results

    hp_obs: dict[int, list[tuple[str, int]]] = {idx: [] for idx in hp_specs}
    comp_pieces: dict[int, list[tuple[str, str]]] = {idx: [] for idx in comp_specs}
    hp_bases = {run[2] for run in hp_specs.values()}
    run_counts: dict[tuple[int, int], defaultdict[str, Counter[int]]] = {}
    runs_by_class: defaultdict[tuple[str, int], list[tuple[int, int]]] = defaultdict(list)
    max_len = settings.hp_max_run_len
    if hp_bases:
        min_len = min(
            MIN_RUN,
            *(max(1, (e - s) - d) for s, e, _b, d in hp_specs.values()),
        )
        for st, e, b in _runs(cons, min_len):
            length = e - st
            if b in hp_bases and length <= max_len:
                run_counts[(st, e)] = defaultdict(Counter)
                runs_by_class[(b, length)].append((st, e))

    n_cons = len(cons)
    hp_se = {idx: (st, e) for idx, (st, e, _b, _d) in hp_specs.items()}
    comp_items = [(idx, lo, hi) for idx, (_st, _en, _p, lo, hi) in comp_specs.items()]
    loaded_classes: set[tuple[str, int]] | None = None
    if hp_specs and not comp_items and len(reads) >= 4 * settings.hp_stutter_min_class_reads:
        needed: set[tuple[str, int]] = set()
        for r_start, r_end, r_base, d in hp_specs.values():
            ev_len, no_len = r_end - r_start, (r_end - r_start) - d
            needed.add((r_base, no_len))
            if settings.hp_stutter_model != "shift":
                needed.add((r_base, ev_len))
                for target in (no_len, ev_len):
                    found_cls = 0
                    for m in sorted(
                        range(MIN_RUN, max_len + 1), key=lambda m: (abs(m - target), m)
                    ):
                        n_p = sum(
                            1
                            for st, e in runs_by_class.get((r_base, m), ())
                            if not st <= r_start < e
                        )
                        if n_p >= settings.hp_stutter_min_class_runs:
                            needed.add((r_base, m))
                            found_cls += 1
                            if m == target or found_cls == 2:
                                break
        loaded_classes = needed
        peer_set = {(st, e) for cls_k in needed for st, e in runs_by_class.get(cls_k, ())}
    else:
        peer_set = set(run_counts)

    def _build_run_specs(
        ses: set[tuple[int, int]],
    ) -> list[tuple[Any, int, int, str, str | None, str | None]]:
        return sorted(
            (
                (
                    (st, e),
                    st,
                    e,
                    cons[st],
                    cons[st - 1] if st > 0 else None,
                    cons[e] if e < n_cons else None,
                )
                for st, e in ses
            ),
            key=lambda x: x[1],
        )

    cap = settings.hp_max_run_len
    pre = precomputed or {}
    use_cigar = not comp_items and global_columns is _DEFAULT_GLOBAL_COLUMNS

    def _collect(
        target_runs: list[tuple[Any, int, int, str, str | None, str | None]],
        target_peers: set[tuple[int, int]],
        *,
        with_hp_comp: bool,
    ) -> None:
        slice_results = collect_run_support_slices(
            cons,
            reads,
            target_runs,
            target_peers,
            hp_se,
            comp_items,
            pre,
            cap,
            threads,
            use_cigar=use_cigar,
            with_hp_comp=with_hp_comp,
            align_fn=global_columns,
            extract_fn=extract_run_obs,
        )
        for s_hp, s_peer, s_comp in slice_results:
            for idx, rows in s_hp.items():
                hp_obs[idx].extend(rows)
            for se, sm in s_peer.items():
                rc_map = run_counts[se]
                for strand, d in sm.items():
                    rc_map[strand].update(d)
            for idx, pieces in s_comp.items():
                comp_pieces[idx].extend(pieces)

    _collect(_build_run_specs({*hp_se.values(), *peer_set}), peer_set, with_hp_comp=True)

    n_reads = len(reads)
    for idx, run in hp_specs.items():
        r_start, _r_end, r_base, _r_shift = run

        def _counts_for(
            length: int,
            *,
            base: str = r_base,
            exclude: int = r_start,
        ) -> tuple[int, dict[str, Counter[int]]]:
            peers = [
                (st, e) for st, e in runs_by_class.get((base, length), ()) if not st <= exclude < e
            ]
            if (
                loaded_classes is not None
                and (base, length) not in loaded_classes
                and len(peers) >= settings.hp_stutter_min_class_runs
            ):
                loaded_classes.add((base, length))
                p_set = set(peers)
                _collect(_build_run_specs(p_set), p_set, with_hp_comp=False)
            per: dict[str, Counter[int]] = {strand: Counter() for strand in STRANDS}
            for key in peers:
                for strand, c in run_counts[key].items():
                    if strand not in per:
                        per[strand] = Counter()
                    per[strand].update(c)
            return len(peers), per

        obs_list = hp_obs[idx]
        event_prof, no_event_prof = allele_profiles_from_counts(
            _counts_for, run, {st for st, _ in obs_list}, settings
        )
        results[idx] = _homopolymer_support_from_obs(
            n_reads, obs_list, event_prof, no_event_prof, run, settings
        )

    for idx, (start, end, parent, _lo, _hi) in comp_specs.items():
        results[idx] = _competition_support_from_pieces(
            cons, comp_pieces[idx], start, end, parent, context_bp, settings
        )
    return results
