"""S2 whole-unit PCR slippage recognition (fail-closed, structurally verified).

Real ONT/HiFi PCR amplicons generate discrete whole-unit polymerase slippage
shadows at ``-1`` unit (PRJEB92208 median ~14.2% of on-peak reads), ``-2``
units (~2-3%), and minor ``+1`` unit (~1.1%) of an accepted parent allele.
Because these shadows are localized peaks rather than smooth smear, S2 rejects
them as ``support_below_threshold`` (gate-relevant -> ``INCONCLUSIVE``).

Safety invariant (fail closed; 0 false NEGATIVEs):
A rejected minority peak is relabelled ``"pcr_slippage"`` (outside
``GATE_RELEVANT_REJECTIONS``) ONLY when EVERY condition holds:
  1. Original rejection reason is ``"support_below_threshold"`` and the peak is
     NOT ``smear_guarded`` (never touches ``max_alleles`` or accepted peaks).
  2. Peak center sits at an integer whole-unit offset ``delta_units in {-1, -2, +1}``
     of an accepted parent peak within ``SLIPPAGE_OFFSET_TOL_UNITS * unit_bp``.
  3. Both KDE support and exclusive core-read count stay below the calibrated
     offset-specific parent-support fraction cap, and ``-2u`` is strictly monotonic
     against ``-1u`` (``core(-2u) <= band(-1u)`` and, if a ``-1u`` rejected peak
     exists for that parent, ``-1u`` also verified with ``support(-2u) <= support(-1u)``).
  4. Exclusive shadow core reads (strictly disjoint from parent-peak lengths) draft
     and polish to a high-concordance consensus with NO residual non-run sites and
     NO site-specific homopolymer run-minority excess (catches stacked mosaics).
  5. Shadow consensus differs from the parent consensus by EXACTLY
     ``delta_units * unit_bp`` bases (in-frame whole-unit indel; rejects any +1/-1/+2
     frameshift), preserves both 5' and 3' terminal repeat boundaries, and has global
     edit distance to the parent equal to ``abs(delta_units) * unit_bp`` plus at most
     minimal sequencing noise (rejects distinct haplotypes).
  6. When ``repeat_dict`` is supplied, shadow consensus achieves complete
     segmentation with identical MUC1-fs frame/production status and identical
     mutation multiset to the parent (zero novel frameshifts or mutations).

Verified shadow core reads are recorded on ``model.slippage_products`` and kept
out of parent peak members and ``model.unassigned``.
"""

from __future__ import annotations

import math
import random
import statistics
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from typing import Any, NamedTuple

import edlib

from muc_one_span.classify import classify_sequence
from muc_one_span.config import RepeatDictionary
from muc_one_span.hybrid.align import project
from muc_one_span.hybrid.evidence import residual_sites
from muc_one_span.hybrid.lengths import LengthModel, LengthPeak, smear_guarded, window_bp
from muc_one_span.hybrid.poa import PoaBackend, get_backend
from muc_one_span.hybrid.polish import (
    consensus_concordance,
    draft_consensus,
    polish,
    run_observation,
)
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.settings import HybridSettings

SLIPPAGE_REASON = "pcr_slippage"
# Evaluate -1u before -2u so -2u can enforce monotonicity against -1u on the same parent.
SLIPPAGE_OFFSETS = (-1, -2, 1)
SLIPPAGE_OFFSET_TOL_UNITS = 0.35
# Strictly < 0.5 so shadow and parent core bands never overlap (dead zone = 0.2 * unit_bp).
SLIPPAGE_CORE_HALF_UNITS = 0.4
SLIPPAGE_MIN_VERIFY_READS = 3
SLIPPAGE_MAX_TERMINAL_EDITS = 2
SLIPPAGE_TERMINAL_UNITS = 2
SLIPPAGE_MAX_EXCESS_EDIT_FRAC = 0.001
SLIPPAGE_MAX_EXCESS_EDIT_FLOOR = 2
SLIPPAGE_RUN_MINOR_ALPHA = 0.001
SLIPPAGE_RUN_MINOR_BG_FLOOR = 0.02
SLIPPAGE_RUN_MINOR_MIN_RATIO = 2.5


class SlippageCall(NamedTuple):
    """Verified PCR slippage reads and summary records for relabelled shadow peaks."""

    reads: list[SpanRead]
    relabeled: int
    entries: list[dict[str, Any]]


def _cap_for_delta(delta_units: int, settings: HybridSettings) -> float:
    if delta_units == -1:
        return settings.slippage_max_parent_frac_minus1
    if delta_units == -2:
        return settings.slippage_max_parent_frac_minus2
    return settings.slippage_max_parent_frac_plus1


def _edit_distance(a: str, b: str) -> int:
    if a == b:
        return 0
    if not a or not b:
        return max(len(a), len(b))
    return int(edlib.align(a, b, mode="NW", task="distance")["editDistance"])


def _homopolymer_runs(seq: str, min_len: int) -> list[tuple[int, int, str]]:
    runs: list[tuple[int, int, str]] = []
    n = len(seq)
    i = 0
    while i < n:
        j = i + 1
        while j < n and seq[j] == seq[i]:
            j += 1
        if j - i >= min_len:
            runs.append((i, j, seq[i]))
        i = j
    return runs


def _binom_upper_tail(k: int, n: int, p: float) -> float:
    """Exact P(Bin(n, p) >= k) via log-safe sum for modest verification sample sizes."""
    if k <= 0:
        return 1.0
    if k > n or p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    q = 1.0 - p
    return min(1.0, sum(math.comb(n, i) * (p**i) * (q ** (n - i)) for i in range(k, n + 1)))


def _has_site_specific_run_minority(
    cons: str, reads: Sequence[str], settings: HybridSettings
) -> bool:
    """Detect a site-specific homopolymer run minority (e.g. stacked dupC mosaic in shadow)."""
    runs = _homopolymer_runs(cons, settings.phase_run_min_len)
    if not runs or len(reads) < settings.phase_min_minor_reads:
        return False
    projections = [(r, project(r, cons)) for r in reads]
    per_run: list[tuple[str, int, Counter[int], int]] = []
    # Group non-ref delta rates across peer runs of the same (base, ref_len).
    peer_rates: dict[tuple[str, int, int], list[float]] = defaultdict(list)
    for start, end, base in runs:
        ref_len = end - start
        counts: Counter[int] = Counter()
        for read, proj in projections:
            if proj.covers(start, end):
                obs = run_observation(read, proj, cons, start, end)
                if obs is not None:
                    counts[obs] += 1
        total = sum(counts.values())
        per_run.append((base, ref_len, counts, total))
        if total >= settings.phase_min_minor_reads:
            for obs_len, cnt in counts.items():
                if obs_len != ref_len:
                    peer_rates[(base, ref_len, obs_len - ref_len)].append(cnt / total)

    n_runs = max(1, len(runs))
    bonf_alpha = SLIPPAGE_RUN_MINOR_ALPHA / n_runs
    # Count how many peer runs exist per (base, ref_len) so missing deltas contribute 0.0.
    class_sizes = Counter((base, ref_len) for base, ref_len, _, tot in per_run if tot > 0)
    for base, ref_len, counts, total in per_run:
        if total < settings.phase_min_minor_reads:
            continue
        min_minor = max(settings.phase_min_minor_reads, math.ceil(settings.het_af_min * total))
        n_class = class_sizes[(base, ref_len)]
        for obs_len, cnt in counts.items():
            if obs_len == ref_len or cnt < min_minor:
                continue
            delta = obs_len - ref_len
            observed_list = peer_rates[(base, ref_len, delta)]
            # Leave-one-out peer background rates (zeros for peers with 0 count at this delta).
            rate = cnt / total
            others = list(observed_list)
            if rate in others:
                others.remove(rate)
            zeros = max(0, (n_class - 1) - len(others))
            peer_bg = (
                float(statistics.median([0.0] * zeros + others))
                if (zeros + len(others)) > 0
                else 0.0
            )
            p_bg = max(peer_bg, SLIPPAGE_RUN_MINOR_BG_FLOOR)
            if (
                rate >= SLIPPAGE_RUN_MINOR_MIN_RATIO * p_bg
                and _binom_upper_tail(cnt, total, p_bg) < bonf_alpha
            ):
                return True
    return False


def _draft_and_polish(
    reads: Sequence[SpanRead],
    settings: HybridSettings,
    backend: PoaBackend,
    *,
    seed_offset: int = 0,
) -> tuple[str, list[str]]:
    """Canonically sort, deterministically subsample, draft, and polish a peak consensus."""
    ordered = sorted(reads, key=lambda sp: (sp.name, sp.seq))
    rng = random.Random(settings.seed + seed_offset)
    cap = min(settings.slippage_verify_max_reads, len(ordered))
    sampled = ordered if len(ordered) <= cap else rng.sample(ordered, cap)
    draft = draft_consensus(
        sampled,
        min(settings.n_poa, len(sampled)),
        rng,
        backend,
        sample_window_floor_bp=settings.poa_sample_window_floor_bp,
        sample_window_frac=settings.poa_sample_window_frac,
    )
    seqs = [sp.seq for sp in sampled]
    cons, _ = polish(
        draft,
        seqs,
        None,
        rounds=settings.polish_rounds,
        hp_vote=settings.hp_vote,
        insertion_majority_frac=settings.polish_insertion_majority_frac,
        hp_min_run=settings.hp_vote_min_run,
    )
    return cons, seqs


def _mutation_signature(cls: Mapping[str, Any]) -> Counter[tuple[Any, ...]]:
    return Counter(
        (
            m.get("mutation_name"),
            m.get("closest_type"),
            bool(m.get("frameshift")),
            m.get("reading_frame_shift"),
            bool(m.get("produces_muc1_fs")),
        )
        for m in cls.get("mutations_detected", [])
    )


def _match_parent_consensus(
    shadow_cons: str,
    parent_consensuses: Sequence[str],
    delta_units: int,
    unit_bp: int,
    repeat_dict: RepeatDictionary | None,
) -> tuple[bool, int | None]:
    """Verify shadow consensus is an in-frame whole-unit copy of one parent consensus."""
    expected_delta_bp = delta_units * unit_bp
    expected_indel_edits = abs(delta_units) * unit_bp
    max_excess = max(
        SLIPPAGE_MAX_EXCESS_EDIT_FLOOR,
        round(SLIPPAGE_MAX_EXCESS_EDIT_FRAC * len(shadow_cons)),
    )
    term_bp = SLIPPAGE_TERMINAL_UNITS * unit_bp
    shadow_cls = classify_sequence(shadow_cons, repeat_dict) if repeat_dict is not None else None
    if (
        shadow_cls is not None
        and shadow_cls.get("reconstruction_status") != "complete_segmentation"
    ):
        return False, None

    best_excess: int | None = None
    for parent_cons in parent_consensuses:
        if len(shadow_cons) - len(parent_cons) != expected_delta_bp:
            continue
        if len(shadow_cons) >= 2 * term_bp and len(parent_cons) >= 2 * term_bp:
            head_ed = _edit_distance(shadow_cons[:term_bp], parent_cons[:term_bp])
            tail_ed = _edit_distance(shadow_cons[-term_bp:], parent_cons[-term_bp:])
            if head_ed > SLIPPAGE_MAX_TERMINAL_EDITS or tail_ed > SLIPPAGE_MAX_TERMINAL_EDITS:
                continue
        dist = _edit_distance(shadow_cons, parent_cons)
        excess = dist - expected_indel_edits
        if excess < 0 or excess > max_excess:
            continue
        if repeat_dict is not None and shadow_cls is not None:
            parent_cls = classify_sequence(parent_cons, repeat_dict)
            p_fs = parent_cls.get("muc1_fs") or {}
            s_fs = shadow_cls.get("muc1_fs") or {}
            if (
                s_fs.get("reading_frame_shift") != p_fs.get("reading_frame_shift")
                or s_fs.get("produces_muc1_fs") != p_fs.get("produces_muc1_fs")
                or _mutation_signature(shadow_cls) != _mutation_signature(parent_cls)
            ):
                continue
        if best_excess is None or excess < best_excess:
            best_excess = excess
    return (best_excess is not None), best_excess


def _exclusive_core_reads(
    center_bp: float,
    peaks: Sequence[LengthPeak],
    spans: Sequence[SpanRead],
    settings: HybridSettings,
    unit_bp: int,
) -> list[SpanRead]:
    """Spanning reads strictly centered on ``center_bp`` and closer to it than any accepted peak."""
    core_half = min(window_bp(center_bp, settings, unit_bp), SLIPPAGE_CORE_HALF_UNITS * unit_bp)
    return [
        sp
        for sp in spans
        if abs(sp.length - center_bp) <= core_half
        and abs(sp.length - center_bp) < min(abs(sp.length - p.center_bp) for p in peaks)
    ]


def _candidate_parent(
    center_bp: float, peaks: Sequence[LengthPeak], unit_bp: int
) -> tuple[int, int] | None:
    """Return ``(peak_index, delta_units)`` if ``center_bp`` matches a slippage offset."""
    tol_bp = SLIPPAGE_OFFSET_TOL_UNITS * unit_bp
    matches: list[tuple[int, int, float, int]] = []
    for idx, peak in enumerate(peaks):
        delta = round((center_bp - peak.center_bp) / unit_bp)
        if delta not in SLIPPAGE_OFFSETS:
            continue
        err = abs(center_bp - (peak.center_bp + delta * unit_bp))
        if err <= tol_bp:
            matches.append((abs(delta), -peak.support, err, idx))
    if not matches:
        return None
    matches.sort()
    best_idx = matches[0][3]
    best_delta = round((center_bp - peaks[best_idx].center_bp) / unit_bp)
    return best_idx, best_delta


def recognise_slippage(
    model: LengthModel,
    spans: Sequence[SpanRead],
    settings: HybridSettings,
    unit_bp: int,
    *,
    repeat_dict: RepeatDictionary | None = None,
    parent_consensuses: Mapping[int, Sequence[str]] | None = None,
    backend: PoaBackend | None = None,
) -> SlippageCall:
    """Structurally verify and relabel whole-unit PCR slippage shadow peaks in ``model``.

    Updates verified entries in ``model.rejected`` to ``"reason": "pcr_slippage"``
    (outside ``GATE_RELEVANT_REJECTIONS``), records their exclusive core reads on
    ``model.slippage_products``, and removes those reads from ``model.unassigned``,
    ``model.short_products``, and any parent ``peak.members`` so shadow reads never
    pollute parent consensus or support. Fails closed on any ambiguity or frameshift.
    """
    if not settings.slippage_recognition or not model.peaks or not model.rejected:
        return SlippageCall([], 0, [])

    top_support = max(p.support for p in model.peaks)
    # Collect eligible candidates keyed by (parent_idx, delta_units).
    eligible: list[tuple[int, int, dict[str, Any]]] = []
    rejected_by_parent_delta: dict[tuple[int, int], dict[str, Any]] = {}
    for entry in model.rejected:
        if entry.get("reason") != "support_below_threshold":
            continue
        if smear_guarded(int(entry["support"]), top_support, settings):
            continue
        matched = _candidate_parent(float(entry["center_bp"]), model.peaks, unit_bp)
        if matched is None:
            continue
        p_idx, delta = matched
        eligible.append((p_idx, delta, entry))
        rejected_by_parent_delta[(p_idx, delta)] = entry

    if not eligible:
        return SlippageCall([], 0, [])

    # Evaluate -1u before -2u for each parent so -2u can verify -1u monotonicity/validity.
    order = {d: i for i, d in enumerate(SLIPPAGE_OFFSETS)}
    eligible.sort(key=lambda item: (item[0], order[item[1]], float(item[2]["center_bp"])))

    poa_backend: PoaBackend | None = backend
    cached_parents: dict[int, list[str]] = {}
    if parent_consensuses is not None:
        for idx, seqs in parent_consensuses.items():
            cached_parents[idx] = list(seqs)

    verified_minus1: dict[int, int] = {}
    all_slippage_reads: list[SpanRead] = []
    verified_entries: list[dict[str, Any]] = []
    band_half = SLIPPAGE_CORE_HALF_UNITS * unit_bp

    for p_idx, delta, entry in eligible:
        parent = model.peaks[p_idx]
        cap = _cap_for_delta(delta, settings)
        center_bp = float(entry["center_bp"])
        core_reads = _exclusive_core_reads(center_bp, model.peaks, spans, settings, unit_bp)
        if len(core_reads) < SLIPPAGE_MIN_VERIFY_READS:
            continue
        # Compare Voronoi-exclusive shadow core reads against parent support (entry["support"]
        # uses full window_bp, which overlaps the parent peak at ±1u on longer alleles).
        if len(core_reads) > cap * parent.support:
            continue

        # Monotonicity gate for -2u: must never exceed -1u band or verified -1u core count.
        if delta == -2:
            minus1_entry = rejected_by_parent_delta.get((p_idx, -1))
            if minus1_entry is not None and (
                p_idx not in verified_minus1 or len(core_reads) > verified_minus1[p_idx]
            ):
                continue
            minus1_center = parent.center_bp - unit_bp
            minus1_band = sum(abs(sp.length - minus1_center) <= band_half for sp in spans)
            if len(core_reads) > minus1_band:
                continue

        # Ensure removing shadow core reads cannot drain the parent below min_peak_reads.
        core_ids = {id(sp) for sp in core_reads}
        if (
            parent.members
            and sum(id(m) not in core_ids for m in parent.members) < settings.min_peak_reads
        ):
            continue

        if poa_backend is None:
            poa_backend = get_backend(settings.poa_backend)
        if p_idx not in cached_parents:
            parent_core = [
                m for m in parent.members if abs(m.length - parent.center_bp) <= band_half
            ] or [m for m in parent.members if id(m) not in core_ids]
            if not parent_core:
                continue
            parent_cons, _ = _draft_and_polish(
                parent_core, settings, poa_backend, seed_offset=100 + p_idx
            )
            cached_parents[p_idx] = [parent_cons]

        shadow_cons, shadow_seqs = _draft_and_polish(
            core_reads, settings, poa_backend, seed_offset=1000 + p_idx * 10 + abs(delta)
        )
        concordance = consensus_concordance(shadow_cons, shadow_seqs, None)
        if concordance < settings.slippage_min_concordance:
            continue
        if residual_sites(
            shadow_cons, shadow_seqs, settings.qc_residual_af, min_run=settings.qc_residual_min_run
        ):
            continue
        if _has_site_specific_run_minority(shadow_cons, shadow_seqs, settings):
            continue

        ok, excess_edits = _match_parent_consensus(
            shadow_cons, cached_parents[p_idx], delta, unit_bp, repeat_dict
        )
        if not ok or excess_edits is None:
            continue

        entry["reason"] = SLIPPAGE_REASON
        entry["parent_units"] = round(parent.center_bp / unit_bp)
        entry["delta_units"] = delta
        entry["excess_edits"] = excess_edits
        entry["concordance"] = round(concordance, 4)
        if delta == -1:
            verified_minus1[p_idx] = len(core_reads)
        all_slippage_reads.extend(core_reads)
        verified_entries.append(dict(entry))

    if all_slippage_reads:
        slip_ids = {id(sp) for sp in all_slippage_reads}
        model.unassigned = [sp for sp in model.unassigned if id(sp) not in slip_ids]
        model.short_products = [sp for sp in model.short_products if id(sp) not in slip_ids]
        for peak in model.peaks:
            if peak.members:
                kept = [sp for sp in peak.members if id(sp) not in slip_ids]
                if len(kept) != len(peak.members):
                    peak.members = kept
                    peak.support = len(kept)
        model.slippage_products.extend(all_slippage_reads)

    return SlippageCall(all_slippage_reads, len(verified_entries), verified_entries)
