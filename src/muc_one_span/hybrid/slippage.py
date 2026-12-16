"""S2 whole-unit PCR slippage recognition and ±1u flank-subclone guard (fail-closed).

Real ONT/HiFi PCR amplicons generate discrete whole-unit slippage shadows at ``-1u``
(~14% median), ``-2u`` (~2-3%), and ``+1u`` (~1%) of an accepted parent allele. A
rejected minority peak is relabelled ``"pcr_slippage"`` (outside
``GATE_RELEVANT_REJECTIONS``) ONLY when:
  1. Reason is ``"support_below_threshold"`` and not ``smear_guarded``.
  2. Center sits at ``delta_units in {-1, -2, +1}`` of an accepted parent within
     ``SLIPPAGE_OFFSET_TOL_UNITS * unit_bp``, within parent-support caps and ``-2u``
     monotonic against ``-1u``, without jointly draining the parent below ``min_peak_reads``.
  3. Exclusive shadow core reads polish to high concordance with zero column, insertion,
     clean-run, or bounded-impure within-run heterogeneity (catching stacked mosaics).
  4. Shadow consensus differs from parent by ``delta_units * unit_bp`` bases, preserves
     terminal repeat boundaries, has minimal excess edit distance, and (with ``repeat_dict``)
     achieves complete segmentation with identical MUC1-fs frame and mutation signature.

Also checks tight ±1u sub-bands absorbed into an accepted parent peak's flank so hidden
frameshifted or mosaic subclones without a KDE peak still fail closed.
"""

from __future__ import annotations

import random
from collections import Counter
from collections.abc import Mapping, Sequence
from typing import Any, NamedTuple

from muc_one_span.classify import classify_sequence
from muc_one_span.config import RepeatDictionary
from muc_one_span.hybrid.known_events import KnownEventSites, known_event_sites
from muc_one_span.hybrid.lengths import (
    GATE_RELEVANT_REJECTIONS,
    LengthModel,
    LengthPeak,
    smear_guarded,
    window_bp,
)
from muc_one_span.hybrid.poa import PoaBackend, get_backend
from muc_one_span.hybrid.polish import consensus_concordance, draft_consensus, polish
from muc_one_span.hybrid.slippage_qc import (
    SLIPPAGE_MIN_VERIFY_READS,
    ShadowHet,
    shadow_heterogeneity,
)
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.repeat_alignment import edit_distance
from muc_one_span.settings import HybridSettings

SLIPPAGE_REASON = "pcr_slippage"
# Evaluate -1u before -2u so -2u can enforce monotonicity against -1u on the same parent.
SLIPPAGE_OFFSETS = (-1, -2, 1)
FLANK_SUBCLONE_OFFSETS = (-1, 1)
FLANK_SUBCLONE_MIN_PARENT_FRAC = 0.05
SLIPPAGE_OFFSET_TOL_UNITS = 0.35
# Strictly < 0.5 so shadow and parent core bands never overlap while still capturing -1u ins25bp (+25bp).
SLIPPAGE_CORE_HALF_UNITS = 0.48
SLIPPAGE_MAX_TERMINAL_EDITS = 2
SLIPPAGE_TERMINAL_UNITS = 2
SLIPPAGE_MAX_EXCESS_EDIT_FRAC = 0.001
SLIPPAGE_MAX_EXCESS_EDIT_FLOOR = 2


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


def _draft_and_polish(
    reads: Sequence[SpanRead],
    settings: HybridSettings,
    backend: PoaBackend,
    *,
    seed_offset: int = 0,
) -> tuple[str, list[SpanRead]]:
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
    strands = [sp.strand for sp in sampled]
    cons, _ = polish(
        draft,
        seqs,
        None,
        rounds=settings.polish_rounds,
        hp_vote=settings.hp_vote,
        insertion_majority_frac=settings.polish_insertion_majority_frac,
        hp_min_run=settings.hp_vote_min_run,
        full_strands=strands,
    )
    return cons, sampled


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


def _same_classification_profile(
    shadow_cls: Mapping[str, Any], parent_cls: Mapping[str, Any]
) -> bool:
    p_fs = parent_cls.get("muc1_fs") or {}
    s_fs = shadow_cls.get("muc1_fs") or {}
    return (
        s_fs.get("reading_frame_shift") == p_fs.get("reading_frame_shift")
        and s_fs.get("produces_muc1_fs") == p_fs.get("produces_muc1_fs")
        and _mutation_signature(shadow_cls) == _mutation_signature(parent_cls)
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
            head_ed = edit_distance(shadow_cons[:term_bp], parent_cons[:term_bp])
            tail_ed = edit_distance(shadow_cons[-term_bp:], parent_cons[-term_bp:])
            if head_ed > SLIPPAGE_MAX_TERMINAL_EDITS or tail_ed > SLIPPAGE_MAX_TERMINAL_EDITS:
                continue
        dist = edit_distance(shadow_cons, parent_cons)
        excess = dist - expected_indel_edits
        if excess < 0 or excess > max_excess:
            continue
        if (
            repeat_dict is not None
            and shadow_cls is not None
            and not _same_classification_profile(
                shadow_cls, classify_sequence(parent_cons, repeat_dict)
            )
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
    *,
    half_units: float = SLIPPAGE_CORE_HALF_UNITS,
    peak_centers: Sequence[float] | None = None,
) -> list[SpanRead]:
    """Spanning reads strictly centered on ``center_bp`` and closer to it than any accepted peak."""
    core_half = min(window_bp(center_bp, settings, unit_bp), half_units * unit_bp)
    centers = peak_centers if peak_centers is not None else [p.center_bp for p in peaks]
    return [
        sp
        for sp in spans
        if abs(sp.length - center_bp) <= core_half
        and abs(sp.length - center_bp) < min(abs(sp.length - c) for c in centers)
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


def _parent_consensuses_for(
    p_idx: int,
    parent: LengthPeak,
    exclude_ids: set[int],
    cached_parents: dict[int, list[str]],
    settings: HybridSettings,
    backend: PoaBackend,
    band_half: float | None = None,
) -> list[str]:
    if p_idx not in cached_parents:
        avail = [m for m in parent.members if id(m) not in exclude_ids]
        core = (
            avail
            if band_half is None
            else [m for m in avail if abs(m.length - parent.center_bp) <= band_half] or avail
        )
        if not core:
            return []
        cons, _ = _draft_and_polish(core, settings, backend, seed_offset=100 + p_idx)
        cached_parents[p_idx] = [cons]
    return cached_parents[p_idx]


def _parent_benign_repeats(
    parents: Sequence[str],
    repeat_dict: RepeatDictionary | None,
    cls_cache: dict[str, dict[str, Any]],
) -> set[int]:
    if repeat_dict is None:
        return set()
    return {
        m["repeat_index"]
        for pc in parents
        for m in cls_cache.setdefault(pc, classify_sequence(pc, repeat_dict)).get(
            "mutations_detected", []
        )
        if m.get("mutation_type") == "benign_inframe" and isinstance(m.get("repeat_index"), int)
    }


def _flank_band_flagged(
    band_cons: str,
    parents: Sequence[str],
    repeat_dict: RepeatDictionary | None,
    cls_cache: dict[str, dict[str, Any]],
    het: ShadowHet,
    benign_idx: set[int],
) -> bool:
    """True when a ±1u flank band carries a novel MUC1-fs/frameshift or stacked mosaic signal."""
    if het.flagged:
        return True
    if repeat_dict is None:
        return all((len(band_cons) - len(pc)) % 3 != 0 for pc in parents)
    band_cls = classify_sequence(band_cons, repeat_dict)
    if (band_cls.get("muc1_fs") or {}).get("produces_muc1_fs") is True and not any(
        _same_classification_profile(
            band_cls, cls_cache.setdefault(pc, classify_sequence(pc, repeat_dict))
        )
        for pc in parents
    ):
        b_muts = [m for m in band_cls.get("mutations_detected", []) if m.get("produces_muc1_fs")]
        # Random-deletion slippage across a parent benign_inframe long run (e.g. C13 + C7)
        # can average to C11 at the same locus without a real frameshift subclone.
        if not (
            het.col_hits > 2
            and benign_idx
            and b_muts
            and all(
                isinstance(bm.get("repeat_index"), int)
                and any(abs(bm["repeat_index"] - bi) <= 1 for bi in benign_idx)
                for bm in b_muts
            )
        ):
            return True
    return False


def _flag_flank_subclones(
    model: LengthModel,
    spans: Sequence[SpanRead],
    claimed_ids: set[int],
    cached_parents: dict[int, list[str]],
    settings: HybridSettings,
    unit_bp: int,
    repeat_dict: RepeatDictionary | None,
    poa_backend: PoaBackend | None,
    known: KnownEventSites,
    repeat_seqs: set[str] | None,
) -> None:
    """Detect pathogenic/frameshifted ±1u subclones absorbed into an accepted parent peak flank."""
    tol_bp = SLIPPAGE_OFFSET_TOL_UNITS * unit_bp
    available = [sp for sp in spans if id(sp) not in claimed_ids] if claimed_ids else spans
    cls_cache: dict[str, dict[str, Any]] = {}

    for p_idx, parent in enumerate(model.peaks):
        min_band = max(
            settings.min_peak_reads, int(FLANK_SUBCLONE_MIN_PARENT_FRAC * parent.support)
        )
        # Cheap pre-check before POA: 0.35u lower bound keeps -1u ins25bp (+25bp from -1u)
        # even when ONT deletion bias shifts parent.center_bp downward.
        if (
            sum(
                0.35 * unit_bp <= abs(sp.length - parent.center_bp) <= 1.8 * unit_bp
                for sp in available
            )
            < min_band
        ):
            continue
        poa_backend = poa_backend or get_backend(settings.poa_backend)
        parents = _parent_consensuses_for(
            p_idx, parent, claimed_ids, cached_parents, settings, poa_backend
        )
        if not parents:
            continue
        ref_bp = float(len(parents[0]))
        peak_centers = [ref_bp if i == p_idx else q.center_bp for i, q in enumerate(model.peaks)]
        dual_strand_parent = (
            sum(m.strand == "+" for m in parent.members) >= settings.hp_min_strand_reads
            and sum(m.strand == "-" for m in parent.members) >= settings.hp_min_strand_reads
        )
        benign_idx = _parent_benign_repeats(parents, repeat_dict, cls_cache)

        for delta in FLANK_SUBCLONE_OFFSETS:
            band_center = ref_bp + delta * unit_bp
            if any(abs(q.center_bp - band_center) <= tol_bp for q in model.peaks) or any(
                (r.get("reason") in GATE_RELEVANT_REJECTIONS or r.get("reason") == SLIPPAGE_REASON)
                and abs(float(r["center_bp"]) - band_center) <= tol_bp
                for r in model.rejected
            ):
                continue
            band_reads = _exclusive_core_reads(
                band_center,
                model.peaks,
                available,
                settings,
                unit_bp,
                half_units=SLIPPAGE_CORE_HALF_UNITS,
                peak_centers=peak_centers,
            )
            if len(band_reads) < min_band:
                continue
            # Single-strand length shift is strand-specific stutter, not a real subclone.
            if dual_strand_parent and (
                not any(sp.strand == "+" for sp in band_reads)
                or not any(sp.strand == "-" for sp in band_reads)
            ):
                continue
            band_cons, _ = _draft_and_polish(
                band_reads, settings, poa_backend, seed_offset=2000 + p_idx * 10 + abs(delta)
            )
            # Skip Gaussian-tail parent reads whose consensus polishes back to 0u length.
            if all(
                abs((len(band_cons) - len(pc)) - delta * unit_bp) > unit_bp // 2 for pc in parents
            ):
                continue
            het = shadow_heterogeneity(
                band_cons,
                band_reads,
                settings,
                unit_bp,
                known=known,
                repeat_seqs=repeat_seqs,
                allow_col_snps=True,
                benign_repeats=benign_idx,
                seed_offset=2000 + p_idx * 10 + abs(delta),
            )
            if _flank_band_flagged(band_cons, parents, repeat_dict, cls_cache, het, benign_idx):
                model.rejected.append(
                    {
                        "center_bp": round(band_center, 1),
                        "units": round(band_center / unit_bp),
                        "support": len(band_reads),
                        "reason": "support_below_threshold",
                        "flank_subclone": True,
                        "parent_units": round(ref_bp / unit_bp),
                        "delta_units": delta,
                    }
                )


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

    Relabels verified entries in ``model.rejected`` to ``"pcr_slippage"``, records exclusive
    core reads in ``model.slippage_products`` (removing them from parent/unassigned pools),
    and runs the fail-closed ±1u flank-subclone guard.
    """
    if not model.peaks:
        return SlippageCall([], 0, [])

    poa_backend: PoaBackend | None = backend
    cached_parents = {idx: list(seqs) for idx, seqs in (parent_consensuses or {}).items()}
    claimed_ids: set[int] = set()
    all_slippage_reads: list[SpanRead] = []
    verified_entries: list[dict[str, Any]] = []
    band_half = SLIPPAGE_CORE_HALF_UNITS * unit_bp
    known = (
        known_event_sites(repeat_dict, settings) if repeat_dict is not None else KnownEventSites()
    )
    repeat_seqs = (
        {s.upper() for s in repeat_dict.repeats.values()} if repeat_dict is not None else None
    )

    if settings.slippage_recognition and model.rejected:
        top_support = max(p.support for p in model.peaks)
        eligible: list[tuple[int, int, dict[str, Any]]] = []
        rejected_by_parent_delta: dict[tuple[int, int], dict[str, Any]] = {}
        for entry in model.rejected:
            if entry.get("reason") != "support_below_threshold" or smear_guarded(
                int(entry["support"]), top_support, settings
            ):
                continue
            matched = _candidate_parent(float(entry["center_bp"]), model.peaks, unit_bp)
            if matched is not None:
                p_idx, delta = matched
                eligible.append((p_idx, delta, entry))
                rejected_by_parent_delta[(p_idx, delta)] = entry

        order = {d: i for i, d in enumerate(SLIPPAGE_OFFSETS)}
        eligible.sort(key=lambda item: (item[0], order[item[1]], float(item[2]["center_bp"])))
        verified_minus1: dict[int, int] = {}

        for p_idx, delta, entry in eligible:
            parent = model.peaks[p_idx]
            cap = _cap_for_delta(delta, settings)
            core_reads = _exclusive_core_reads(
                float(entry["center_bp"]), model.peaks, spans, settings, unit_bp
            )
            if (
                len(core_reads) < SLIPPAGE_MIN_VERIFY_READS
                or len(core_reads) > cap * parent.support
            ):
                continue
            if delta == -2:
                minus1_entry = rejected_by_parent_delta.get((p_idx, -1))
                if minus1_entry is not None and (
                    p_idx not in verified_minus1 or len(core_reads) > verified_minus1[p_idx]
                ):
                    continue
                if len(core_reads) > sum(
                    abs(sp.length - (parent.center_bp - unit_bp)) <= band_half for sp in spans
                ):
                    continue

            core_ids = {id(sp) for sp in core_reads}
            if any(
                pk.members
                and sum(id(m) not in claimed_ids and id(m) not in core_ids for m in pk.members)
                < settings.min_peak_reads
                for pk in model.peaks
            ):
                continue
            poa_backend = poa_backend or get_backend(settings.poa_backend)
            parents = _parent_consensuses_for(
                p_idx,
                parent,
                claimed_ids | core_ids,
                cached_parents,
                settings,
                poa_backend,
                band_half,
            )
            if not parents:
                continue

            shadow_seed = 1000 + p_idx * 10 + abs(delta)
            shadow_cons, shadow_sampled = _draft_and_polish(
                core_reads, settings, poa_backend, seed_offset=shadow_seed
            )
            concordance = consensus_concordance(
                shadow_cons, [sp.seq for sp in shadow_sampled], None
            )
            if (
                concordance < settings.slippage_min_concordance
                or shadow_heterogeneity(
                    shadow_cons,
                    core_reads,
                    settings,
                    unit_bp,
                    known=known,
                    repeat_seqs=repeat_seqs,
                    allow_col_snps=False,
                    seed_offset=shadow_seed,
                ).flagged
            ):
                continue
            ok, excess_edits = _match_parent_consensus(
                shadow_cons, parents, delta, unit_bp, repeat_dict
            )
            if not ok or excess_edits is None:
                continue

            entry.update(
                reason=SLIPPAGE_REASON,
                parent_units=round(parent.center_bp / unit_bp),
                delta_units=delta,
                excess_edits=excess_edits,
                concordance=round(concordance, 4),
            )
            if delta == -1:
                verified_minus1[p_idx] = len(core_reads)
            all_slippage_reads.extend(sp for sp in core_reads if id(sp) not in claimed_ids)
            claimed_ids.update(core_ids)
            verified_entries.append(dict(entry))

        if all_slippage_reads:
            model.unassigned = [sp for sp in model.unassigned if id(sp) not in claimed_ids]
            model.short_products = [sp for sp in model.short_products if id(sp) not in claimed_ids]
            for peak in model.peaks:
                if peak.members:
                    kept = [sp for sp in peak.members if id(sp) not in claimed_ids]
                    if len(kept) != len(peak.members):
                        peak.members, peak.support = kept, len(kept)
            model.slippage_products.extend(all_slippage_reads)

    _flag_flank_subclones(
        model,
        spans,
        claimed_ids,
        cached_parents,
        settings,
        unit_bp,
        repeat_dict,
        poa_backend,
        known,
        repeat_seqs,
    )
    return SlippageCall(all_slippage_reads, len(verified_entries), verified_entries)
