"""S2 whole-unit PCR slippage recognition and ±1u flank-subclone guard (fail-closed)."""

from __future__ import annotations

import random
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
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
from muc_one_span.hybrid.polish import _runs, consensus_concordance, draft_consensus, polish
from muc_one_span.hybrid.slippage_qc import (
    SLIPPAGE_MIN_VERIFY_READS,
    ParentSlippageModel,
    ShadowHet,
    shadow_heterogeneity,
    unit_bounds,
)
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.hybrid.stats import (
    add_allowed_unit_shifts,
    best_parent_unit_template,
    flex_unit_indices,
    merge_shift_windows,
)
from muc_one_span.repeat_alignment import edit_distance
from muc_one_span.settings import HybridSettings

SLIPPAGE_REASON = "pcr_slippage"
# Evaluate -1u before -2u so -2u can enforce monotonicity against -1u on the same parent.
SLIPPAGE_OFFSETS = (-1, -2, 1)
FLANK_SUBCLONE_OFFSETS = (-1, 1)
FLANK_SUBCLONE_MIN_PARENT_FRAC = 0.05
SLIPPAGE_OFFSET_TOL_UNITS = 0.35
# Strictly < 0.5 so shadow and parent core bands never overlap while capturing -1u ins25bp (+25bp).
SLIPPAGE_CORE_HALF_UNITS = 0.48
SLIPPAGE_MAX_TERMINAL_EDITS = 2
SLIPPAGE_TERMINAL_UNITS = 2
SLIPPAGE_MAX_EXCESS_EDIT_FRAC = 0.001
SLIPPAGE_MAX_EXCESS_EDIT_FLOOR = 2
SLIPPAGE_POLYCLONAL_EDIT_FRAC = 0.005
SLIPPAGE_POLYCLONAL_LEN_TOL_BP = 6
_INHERITED_LONG_MIN_LEN = 8


class SlippageCall(NamedTuple):
    """Verified PCR slippage reads and summary records for relabelled shadow peaks."""

    reads: list[SpanRead]
    relabeled: int
    entries: list[dict[str, Any]]


@dataclass(frozen=True)
class _Ctx:
    settings: HybridSettings
    unit_bp: int
    repeat_dict: RepeatDictionary | None
    repeat_seqs: set[str] | None
    known: KnownEventSites

    def core(
        self,
        center: float,
        peaks: Sequence[LengthPeak],
        spans: Sequence[SpanRead],
        centers: Sequence[float] | None = None,
    ) -> list[SpanRead]:
        half = min(
            window_bp(center, self.settings, self.unit_bp), SLIPPAGE_CORE_HALF_UNITS * self.unit_bp
        )
        p_c = centers if centers is not None else [p.center_bp for p in peaks]
        return [
            sp
            for sp in spans
            if abs(sp.length - center) <= half
            and abs(sp.length - center) < min(abs(sp.length - c) for c in p_c)
        ]


def _cap_for_delta(delta_units: int, settings: HybridSettings) -> float:
    if delta_units == -1:
        return settings.slippage_max_parent_frac_minus1
    return (
        settings.slippage_max_parent_frac_minus2
        if delta_units == -2
        else settings.slippage_max_parent_frac_plus1
    )


def _draft_and_polish(
    reads: Sequence[SpanRead],
    settings: HybridSettings,
    backend: PoaBackend,
    *,
    seed_offset: int = 0,
) -> tuple[str, list[SpanRead]]:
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
    cons, _ = polish(
        draft,
        [sp.seq for sp in sampled],
        None,
        rounds=settings.polish_rounds,
        hp_vote=settings.hp_vote,
        insertion_majority_frac=settings.polish_insertion_majority_frac,
        hp_min_run=settings.hp_vote_min_run,
        full_strands=[sp.strand for sp in sampled],
    )
    return cons, sampled


def _same_profile(s_cls: Mapping[str, Any], p_cls: Mapping[str, Any]) -> bool:
    def _sig(c: Mapping[str, Any]) -> Counter[tuple[Any, ...]]:
        return Counter(
            (
                m.get("mutation_name"),
                m.get("closest_type"),
                bool(m.get("frameshift")),
                m.get("reading_frame_shift"),
                bool(m.get("produces_muc1_fs")),
            )
            for m in c.get("mutations_detected", [])
        )

    pf, sf = p_cls.get("muc1_fs") or {}, s_cls.get("muc1_fs") or {}
    return (
        sf.get("reading_frame_shift") == pf.get("reading_frame_shift")
        and sf.get("produces_muc1_fs") == pf.get("produces_muc1_fs")
        and _sig(s_cls) == _sig(p_cls)
    )


def _match_parent_consensus(
    shadow_cons: str,
    parents: Sequence[str],
    delta_units: int,
    unit_bp: int,
    repeat_dict: RepeatDictionary | None,
) -> tuple[bool, int | None]:
    exp_d, exp_ind, term_bp = (
        delta_units * unit_bp,
        abs(delta_units) * unit_bp,
        SLIPPAGE_TERMINAL_UNITS * unit_bp,
    )
    max_ex = max(
        SLIPPAGE_MAX_EXCESS_EDIT_FLOOR, round(SLIPPAGE_MAX_EXCESS_EDIT_FRAC * len(shadow_cons))
    )
    sh_cls = classify_sequence(shadow_cons, repeat_dict) if repeat_dict is not None else None
    if sh_cls is not None and sh_cls.get("reconstruction_status") != "complete_segmentation":
        return False, None
    best: int | None = None
    for p_cons in parents:
        if len(shadow_cons) - len(p_cons) != exp_d:
            continue
        if (
            len(shadow_cons) >= 2 * term_bp
            and len(p_cons) >= 2 * term_bp
            and (
                edit_distance(shadow_cons[:term_bp], p_cons[:term_bp]) > SLIPPAGE_MAX_TERMINAL_EDITS
                or edit_distance(shadow_cons[-term_bp:], p_cons[-term_bp:])
                > SLIPPAGE_MAX_TERMINAL_EDITS
            )
        ):
            continue
        ex = edit_distance(shadow_cons, p_cons) - exp_ind
        if 0 <= ex <= max_ex and (
            repeat_dict is None
            or sh_cls is None
            or _same_profile(sh_cls, classify_sequence(p_cons, repeat_dict))
        ):
            best = ex if best is None else min(best, ex)
    return (best is not None), best


def _segment_units(seq: str, repeat_seqs: set[str] | None, unit_bp: int) -> list[str]:
    b = unit_bounds(seq, repeat_seqs, unit_bp)
    return [seq[b[i] : b[i + 1]] for i in range(len(b) - 1)]


def _split_merged_segments(units: Sequence[str], unit_bp: int) -> tuple[list[str], bool]:
    out: list[str] = []
    merged = False
    for su in units:
        if len(su) >= round(1.7 * unit_bp):
            merged, n_sub = True, max(2, round(len(su) / unit_bp))
            out.extend(su[i * unit_bp : (i + 1) * unit_bp] for i in range(n_sub - 1))
            out.append(su[(n_sub - 1) * unit_bp :])
        else:
            out.append(su)
    return out, merged


def _build_parent_model(
    target_u: int, parents: Sequence[str], delta: int, unit_bp: int, repeat_seqs: set[str] | None
) -> ParentSlippageModel | None:
    allowed: dict[int, set[str]] = {r: set() for r in range(target_u)}
    compat_longs, raw_wins = [], []
    for p_seq in parents:
        u = _segment_units(p_seq, repeat_seqs, unit_bp)
        if len(u) + delta != target_u:
            continue
        flex = flex_unit_indices(u, SLIPPAGE_TERMINAL_UNITS, unit_bp)
        if not add_allowed_unit_shifts(allowed, u, flex, delta, target_u):
            continue
        long_k = [
            k
            for k, unit in enumerate(u)
            if any(b == "C" for _s, _e, b in _runs(unit, _INHERITED_LONG_MIN_LEN))
        ]
        compat_longs.append(long_k)
        for k in long_k:
            lo_w, hi_w = (
                max(0, k + (delta if delta < 0 else 0)),
                min(target_u - 1, k + (delta if delta > 0 else 0)),
            )
            if lo_w <= hi_w:
                raw_wins.append((lo_w, hi_w))
    if not compat_longs:
        return None
    return ParentSlippageModel(
        {r: frozenset(v) for r, v in allowed.items()},
        merge_shift_windows(compat_longs, raw_wins, delta),
    )


def _match_polyclonal_template(
    sh_cons: str, parents: Sequence[str], delta: int, ctx: _Ctx, pm: ParentSlippageModel | None
) -> tuple[bool, str | None, int | None]:
    if pm is None:
        return False, None, None
    if ctx.repeat_dict is not None:
        s_fs = (classify_sequence(sh_cons, ctx.repeat_dict).get("muc1_fs") or {}).get(
            "produces_muc1_fs"
        ) is True
        p_fs = any(
            (classify_sequence(pc, ctx.repeat_dict).get("muc1_fs") or {}).get("produces_muc1_fs")
            is True
            for pc in parents
        )
        if s_fs and not p_fs:
            return False, None, None
    s_units, merged = _split_merged_segments(
        _segment_units(sh_cons, ctx.repeat_seqs, ctx.unit_bp), ctx.unit_bp
    )
    pad, best = 1 if merged else 0, None
    for p_seq in parents:
        if abs(len(sh_cons) - (len(p_seq) + delta * ctx.unit_bp)) > SLIPPAGE_POLYCLONAL_LEN_TOL_BP:
            continue
        u_units = _segment_units(p_seq, ctx.repeat_seqs, ctx.unit_bp)
        if len(u_units) + delta != len(s_units):
            continue
        flex = flex_unit_indices(u_units, SLIPPAGE_TERMINAL_UNITS, ctx.unit_bp)
        if (t_units := best_parent_unit_template(s_units, u_units, delta, flex)) is None:
            continue
        ok_slots = all(
            any(len(pm.allowed_units.get(j, ())) > 1 for j in range(r - pad, r + pad + 1))
            or any(lo - pad <= r <= hi + pad for lo, hi, _mn, _mx in pm.inherited_long_windows)
            for r, su in enumerate(s_units)
            if su != t_units[r]
        )
        if not ok_slots:
            continue
        t_cand = "".join(t_units)
        ed = edit_distance(sh_cons, t_cand)
        if ed <= max(
            SLIPPAGE_MAX_EXCESS_EDIT_FLOOR, round(SLIPPAGE_POLYCLONAL_EDIT_FRAC * len(t_cand))
        ):
            ok, ex = _match_parent_consensus(t_cand, [p_seq], delta, ctx.unit_bp, ctx.repeat_dict)
            if ok and ex is not None and (best is None or (ed, ex) < (best[0], best[1])):
                best = (ed, ex, t_cand)
    return (True, best[2], best[1]) if best is not None else (False, None, None)


def _candidate_parent(
    center_bp: float, peaks: Sequence[LengthPeak], unit_bp: int
) -> tuple[int, int] | None:
    tol_bp = SLIPPAGE_OFFSET_TOL_UNITS * unit_bp
    matches = [
        (abs(d), -pk.support, err, idx)
        for idx, pk in enumerate(peaks)
        if (d := round((center_bp - pk.center_bp) / unit_bp)) in SLIPPAGE_OFFSETS
        and (err := abs(center_bp - (pk.center_bp + d * unit_bp))) <= tol_bp
    ]
    if not matches:
        return None
    best_idx = min(matches)[3]
    return best_idx, round((center_bp - peaks[best_idx].center_bp) / unit_bp)


def _parent_consensuses_for(
    p_idx: int,
    parent: LengthPeak,
    exclude_ids: set[int],
    cached: dict[int, list[str]],
    settings: HybridSettings,
    backend: PoaBackend,
    band_half: float | None = None,
) -> list[str]:
    if p_idx not in cached:
        avail = [m for m in parent.members if id(m) not in exclude_ids]
        core = (
            avail
            if band_half is None
            else ([m for m in avail if abs(m.length - parent.center_bp) <= band_half] or avail)
        )
        if not core:
            return []
        cached[p_idx] = [_draft_and_polish(core, settings, backend, seed_offset=100 + p_idx)[0]]
    return cached[p_idx]


def _flank_band_flagged(
    band_cons: str,
    parents: Sequence[str],
    repeat_dict: RepeatDictionary | None,
    cls_cache: dict[str, dict[str, Any]],
    het: ShadowHet,
    benign_idx: set[int],
) -> bool:
    if het.flagged:
        return True
    if repeat_dict is None:
        return all((len(band_cons) - len(pc)) % 3 != 0 for pc in parents)
    band_cls = classify_sequence(band_cons, repeat_dict)
    if (band_cls.get("muc1_fs") or {}).get("produces_muc1_fs") is True and not any(
        _same_profile(band_cls, cls_cache.setdefault(pc, classify_sequence(pc, repeat_dict)))
        for pc in parents
    ):
        b_muts = [m for m in band_cls.get("mutations_detected", []) if m.get("produces_muc1_fs")]
        return not (
            het.col_hits > 2
            and benign_idx
            and b_muts
            and all(
                isinstance(bm.get("repeat_index"), int)
                and any(abs(bm["repeat_index"] - bi) <= 1 for bi in benign_idx)
                for bm in b_muts
            )
        )
    return False


def _verify_reads(
    draft_cons: str,
    reads: Sequence[SpanRead],
    parents: Sequence[str],
    delta: int,
    ctx: _Ctx,
    allow_col_snps: bool,
    benign_idx: set[int],
    seed_offset: int,
) -> tuple[str, int | None, ShadowHet, bool]:
    target_u = len(_segment_units(parents[0], ctx.repeat_seqs, ctx.unit_bp)) + delta
    pm = _build_parent_model(target_u, parents, delta, ctx.unit_bp, ctx.repeat_seqs)
    ok, ex = _match_parent_consensus(draft_cons, parents, delta, ctx.unit_bp, ctx.repeat_dict)
    v_cons, drift = draft_cons, False
    if not ok or ex is None:
        ok_p, t_best, p_ex = _match_polyclonal_template(draft_cons, parents, delta, ctx, pm)
        if ok_p and t_best is not None:
            v_cons, ex, drift, ok = t_best, p_ex, True, True
    het = shadow_heterogeneity(
        v_cons,
        reads,
        ctx.settings,
        ctx.unit_bp,
        known=ctx.known,
        repeat_seqs=ctx.repeat_seqs,
        allow_col_snps=allow_col_snps,
        benign_repeats=benign_idx,
        parent_model=pm,
        check_modal_drift=drift,
        seed_offset=seed_offset,
    )
    return v_cons, ex if ok else None, het, drift


def _flag_flank_subclones(
    model: LengthModel,
    spans: Sequence[SpanRead],
    claimed_ids: set[int],
    cached: dict[int, list[str]],
    ctx: _Ctx,
    backend: PoaBackend | None,
) -> None:
    tol_bp, avail = (
        SLIPPAGE_OFFSET_TOL_UNITS * ctx.unit_bp,
        [sp for sp in spans if id(sp) not in claimed_ids] if claimed_ids else spans,
    )
    cls_cache: dict[str, dict[str, Any]] = {}
    for p_idx, parent in enumerate(model.peaks):
        min_band = max(
            ctx.settings.min_peak_reads, int(FLANK_SUBCLONE_MIN_PARENT_FRAC * parent.support)
        )
        if (
            sum(
                0.35 * ctx.unit_bp <= abs(sp.length - parent.center_bp) <= 1.8 * ctx.unit_bp
                for sp in avail
            )
            < min_band
        ):
            continue
        backend = backend or get_backend(ctx.settings.poa_backend)
        if not (
            parents := _parent_consensuses_for(
                p_idx, parent, claimed_ids, cached, ctx.settings, backend
            )
        ):
            continue
        ref_bp = float(len(parents[0]))
        p_centers = [ref_bp if i == p_idx else q.center_bp for i, q in enumerate(model.peaks)]
        dual = (
            sum(m.strand == "+" for m in parent.members) >= ctx.settings.hp_min_strand_reads
            and sum(m.strand == "-" for m in parent.members) >= ctx.settings.hp_min_strand_reads
        )
        benign_idx = {
            m["repeat_index"]
            for pc in parents
            for m in (
                cls_cache.setdefault(pc, classify_sequence(pc, ctx.repeat_dict))
                if ctx.repeat_dict
                else {}
            ).get("mutations_detected", [])
            if m.get("mutation_type") == "benign_inframe" and isinstance(m.get("repeat_index"), int)
        }
        for delta in FLANK_SUBCLONE_OFFSETS:
            band_c = ref_bp + delta * ctx.unit_bp
            has_pk = any(abs(q.center_bp - band_c) <= tol_bp for q in model.peaks)
            has_rej = any(
                (r.get("reason") in GATE_RELEVANT_REJECTIONS or r.get("reason") == SLIPPAGE_REASON)
                and abs(float(r["center_bp"]) - band_c) <= tol_bp
                for r in model.rejected
            )
            if has_pk or has_rej:
                continue
            b_reads = ctx.core(band_c, model.peaks, avail, p_centers)
            if len(b_reads) < min_band or (
                dual
                and (
                    not any(s.strand == "+" for s in b_reads)
                    or not any(s.strand == "-" for s in b_reads)
                )
            ):
                continue
            seed = 2000 + p_idx * 10 + abs(delta)
            b_cons, _ = _draft_and_polish(b_reads, ctx.settings, backend, seed_offset=seed)
            if all(
                abs((len(b_cons) - len(pc)) - delta * ctx.unit_bp) > ctx.unit_bp // 2
                for pc in parents
            ):
                continue
            v_cons, _, het, _ = _verify_reads(
                b_cons, b_reads, parents, delta, ctx, True, benign_idx, seed
            )
            if _flank_band_flagged(v_cons, parents, ctx.repeat_dict, cls_cache, het, benign_idx):
                model.rejected.append(
                    {
                        "center_bp": round(band_c, 1),
                        "units": round(band_c / ctx.unit_bp),
                        "support": len(b_reads),
                        "reason": "support_below_threshold",
                        "flank_subclone": True,
                        "parent_units": round(ref_bp / ctx.unit_bp),
                        "delta_units": delta,
                        "plus_reads": sum(sp.strand == "+" for sp in b_reads),
                        "minus_reads": sum(sp.strand == "-" for sp in b_reads),
                        "parent_support": parent.support,
                    }
                )


def _run_slippage_verification(
    model: LengthModel,
    spans: Sequence[SpanRead],
    settings: HybridSettings,
    unit_bp: int,
    repeat_dict: RepeatDictionary | None,
    parent_consensuses: Mapping[int, Sequence[str]] | None,
    backend: PoaBackend | None,
    *,
    refresh: bool,
) -> SlippageCall:
    if not model.peaks:
        return SlippageCall([], 0, [])
    ctx = _Ctx(
        settings,
        unit_bp,
        repeat_dict,
        {s.upper() for s in repeat_dict.repeats.values()} if repeat_dict is not None else None,
        known_event_sites(repeat_dict, settings) if repeat_dict is not None else KnownEventSites(),
    )
    claimed_ids = {id(sp) for sp in model.slippage_products} if refresh else set()
    verified_minus1: dict[int, int] = {}
    if refresh:
        model.rejected[:] = [r for r in model.rejected if not r.get("flank_subclone")]
        for entry in model.rejected:
            if (
                entry.get("reason") == SLIPPAGE_REASON
                and entry.get("delta_units") == -1
                and (m := _candidate_parent(float(entry["center_bp"]), model.peaks, unit_bp))
                is not None
            ):
                n_c = len(ctx.core(float(entry["center_bp"]), model.peaks, spans))
                verified_minus1[m[0]] = max(verified_minus1.get(m[0], 0), n_c)
    cached = {idx: list(seqs) for idx, seqs in (parent_consensuses or {}).items()}
    entries: list[dict[str, Any]] = []
    all_reads: list[SpanRead] = []
    band_half = SLIPPAGE_CORE_HALF_UNITS * unit_bp
    if settings.slippage_recognition and model.rejected:
        top_support = max(p.support for p in model.peaks)
        eligible, by_pd = [], {}
        for entry in model.rejected:
            if (
                entry.get("reason") == "support_below_threshold"
                and not smear_guarded(int(entry["support"]), top_support, settings)
                and (m := _candidate_parent(float(entry["center_bp"]), model.peaks, unit_bp))
                is not None
            ):
                eligible.append((m[0], m[1], entry))
                by_pd[m] = entry
        order = {d: i for i, d in enumerate(SLIPPAGE_OFFSETS)}
        eligible.sort(key=lambda item: (item[0], order[item[1]], float(item[2]["center_bp"])))
        for p_idx, delta, entry in eligible:
            parent = model.peaks[p_idx]
            core = ctx.core(float(entry["center_bp"]), model.peaks, spans)
            if (
                len(core) < SLIPPAGE_MIN_VERIFY_READS
                or len(core) > _cap_for_delta(delta, settings) * parent.support
            ):
                continue
            m1_miss = by_pd.get((p_idx, -1)) is not None and len(core) > verified_minus1.get(
                p_idx, -1
            )
            m1_band = sum(
                abs(sp.length - (parent.center_bp - unit_bp)) <= band_half for sp in spans
            )
            if delta == -2 and (m1_miss or len(core) > m1_band):
                continue
            core_ids = {id(sp) for sp in core}
            if any(
                pk.members
                and sum(id(m) not in claimed_ids and id(m) not in core_ids for m in pk.members)
                < settings.min_peak_reads
                for pk in model.peaks
            ):
                continue
            backend = backend or get_backend(settings.poa_backend)
            parents = _parent_consensuses_for(
                p_idx, parent, claimed_ids | core_ids, cached, settings, backend, band_half
            )
            if not parents:
                continue
            seed = 1000 + p_idx * 10 + abs(delta)
            sh_cons, sampled = _draft_and_polish(core, settings, backend, seed_offset=seed)
            seqs_s = [sp.seq for sp in sampled]
            if (
                conc := consensus_concordance(sh_cons, seqs_s, None)
            ) < settings.slippage_min_concordance:
                continue
            v_cons, ex, het, drift = _verify_reads(
                sh_cons, core, parents, delta, ctx, False, set(), seed
            )
            if ex is None or het.flagged:
                continue
            if (
                drift
                and (conc := consensus_concordance(v_cons, seqs_s, None))
                < settings.slippage_min_concordance
            ):
                continue
            entry.update(
                reason=SLIPPAGE_REASON,
                parent_units=round(parent.center_bp / unit_bp),
                delta_units=delta,
                excess_edits=ex,
                concordance=round(conc, 4),
            )
            if delta == -1:
                verified_minus1[p_idx] = len(core)
            all_reads.extend(sp for sp in core if id(sp) not in claimed_ids)
            claimed_ids.update(core_ids)
            entries.append(dict(entry))
        if all_reads:
            model.unassigned = [sp for sp in model.unassigned if id(sp) not in claimed_ids]
            model.short_products = [sp for sp in model.short_products if id(sp) not in claimed_ids]
            for pk in model.peaks:
                if pk.members and len(
                    kept := [s for s in pk.members if id(s) not in claimed_ids]
                ) != len(pk.members):
                    pk.members, pk.support = kept, len(kept)
            model.slippage_products.extend(all_reads)
    _flag_flank_subclones(model, spans, claimed_ids, cached, ctx, backend)
    return SlippageCall(all_reads, len(entries), entries)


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
    """Structurally verify and relabel whole-unit PCR slippage shadow peaks in ``model``."""
    return _run_slippage_verification(
        model, spans, settings, unit_bp, repeat_dict, parent_consensuses, backend, refresh=False
    )


def verify_slippage_with_parents(
    model: LengthModel,
    spans: Sequence[SpanRead],
    parent_consensuses: Mapping[int, Sequence[str]] | None,
    settings: HybridSettings,
    unit_bp: int,
    *,
    repeat_dict: RepeatDictionary | None = None,
    backend: PoaBackend | None = None,
) -> SlippageCall:
    """Re-run parent-relative slippage verification using post-phase/post-polish parent consensuses."""
    return _run_slippage_verification(
        model, spans, settings, unit_bp, repeat_dict, parent_consensuses, backend, refresh=True
    )
