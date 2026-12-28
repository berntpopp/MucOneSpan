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
from muc_one_span.hybrid.polish import consensus_concordance, draft_consensus, polish
from muc_one_span.hybrid.slippage_parent import (
    SLIPPAGE_MAX_EXCESS_EDIT_FLOOR,
    SLIPPAGE_MAX_EXCESS_EDIT_FRAC,
    SLIPPAGE_MAX_TERMINAL_EDITS,
    SLIPPAGE_TERMINAL_UNITS,
    build_parent_slippage_model,
    match_polyclonal_template,
    segment_units,
)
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
# Strictly < 0.5 so shadow and parent core bands never overlap while capturing -1u ins25bp (+25bp).
SLIPPAGE_CORE_HALF_UNITS = 0.48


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


def _cap_for_delta(d: int, s: HybridSettings) -> float:
    if d == -1:
        return s.slippage_max_parent_frac_minus1
    return s.slippage_max_parent_frac_minus2 if d == -2 else s.slippage_max_parent_frac_plus1


def _same_profile(shadow_cls: Mapping[str, Any], parent_cls: Mapping[str, Any]) -> bool:
    def _sig(cls: Mapping[str, Any]) -> Counter[tuple[Any, ...]]:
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

    pf, sf = parent_cls.get("muc1_fs") or {}, shadow_cls.get("muc1_fs") or {}
    fs_eq = sf.get("reading_frame_shift") == pf.get("reading_frame_shift")
    fs_eq = fs_eq and sf.get("produces_muc1_fs") == pf.get("produces_muc1_fs")
    return fs_eq and _sig(shadow_cls) == _sig(parent_cls)


def _matches_parent(
    sh_cons: str, parents: Sequence[str], d_u: int, u_bp: int, rd: RepeatDictionary | None
) -> tuple[bool, int | None]:
    exp_d, exp_ind, t_bp = d_u * u_bp, abs(d_u) * u_bp, SLIPPAGE_TERMINAL_UNITS * u_bp
    max_ex = max(
        SLIPPAGE_MAX_EXCESS_EDIT_FLOOR, round(SLIPPAGE_MAX_EXCESS_EDIT_FRAC * len(sh_cons))
    )
    sh_cls = classify_sequence(sh_cons, rd) if rd is not None else None
    if sh_cls is not None and sh_cls.get("reconstruction_status") != "complete_segmentation":
        return False, None
    best: int | None = None
    for pc in parents:
        if len(sh_cons) - len(pc) != exp_d:
            continue
        if len(sh_cons) >= 2 * t_bp and len(pc) >= 2 * t_bp:
            t_bad = edit_distance(sh_cons[:t_bp], pc[:t_bp]) > SLIPPAGE_MAX_TERMINAL_EDITS
            t_bad = (
                t_bad or edit_distance(sh_cons[-t_bp:], pc[-t_bp:]) > SLIPPAGE_MAX_TERMINAL_EDITS
            )
            if t_bad:
                continue
        ex = edit_distance(sh_cons, pc) - exp_ind
        if 0 <= ex <= max_ex and (
            rd is None or sh_cls is None or _same_profile(sh_cls, classify_sequence(pc, rd))
        ):
            best = ex if best is None else min(best, ex)
    return (best is not None), best


def _draft_and_polish(
    reads: Sequence[SpanRead],
    settings: HybridSettings,
    backend: PoaBackend,
    *,
    seed_offset: int = 0,
    threads: int = 1,
) -> tuple[str, list[SpanRead]]:
    ordered = sorted(reads, key=lambda sp: (sp.name, sp.seq))
    rng = random.Random(settings.seed + seed_offset)
    cap = min(settings.slippage_verify_max_reads, len(ordered))
    s_arg = ordered if len(ordered) <= cap else rng.sample(ordered, cap)
    draft = draft_consensus(
        s_arg,
        min(settings.n_poa, len(s_arg)),
        rng,
        backend,
        sample_window_floor_bp=settings.poa_sample_window_floor_bp,
        sample_window_frac=settings.poa_sample_window_frac,
    )
    cons, _ = polish(
        draft,
        [sp.seq for sp in s_arg],
        None,
        rounds=settings.polish_rounds,
        hp_vote=settings.hp_vote,
        insertion_majority_frac=settings.polish_insertion_majority_frac,
        hp_min_run=settings.hp_vote_min_run,
        full_strands=[sp.strand for sp in s_arg],
        threads=threads,
    )
    return cons, s_arg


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
    idx = min(matches)[3]
    return idx, round((center_bp - peaks[idx].center_bp) / unit_bp)


def _parent_consensuses_for(
    p_idx: int,
    parent: LengthPeak,
    exclude_ids: set[int],
    cached: dict[int, list[str]],
    settings: HybridSettings,
    backend: PoaBackend,
    band_half: float | None = None,
    *,
    threads: int = 1,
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
        cached[p_idx] = [
            _draft_and_polish(core, settings, backend, seed_offset=100 + p_idx, threads=threads)[0]
        ]
    return cached[p_idx]


def _flank_band_flagged(
    band_cons: str,
    parents: Sequence[str],
    rd: RepeatDictionary | None,
    cls_cache: dict[str, dict[str, Any]],
    het: ShadowHet,
    benign_idx: set[int],
) -> bool:
    if het.flagged:
        return True
    if rd is None:
        return all((len(band_cons) - len(pc)) % 3 != 0 for pc in parents)
    b_cls = classify_sequence(band_cons, rd)
    if (b_cls.get("muc1_fs") or {}).get("produces_muc1_fs") is not True:
        return False
    if any(
        _same_profile(b_cls, cls_cache.setdefault(pc, classify_sequence(pc, rd))) for pc in parents
    ):
        return False
    b_muts = [m for m in b_cls.get("mutations_detected", []) if m.get("produces_muc1_fs")]
    ok_b = (
        het.col_hits > 2
        and benign_idx
        and b_muts
        and all(
            isinstance(bm.get("repeat_index"), int)
            and any(abs(bm["repeat_index"] - bi) <= 1 for bi in benign_idx)
            for bm in b_muts
        )
    )
    return not ok_b


def _verify_reads(
    draft_cons: str,
    reads: Sequence[SpanRead],
    parents: Sequence[str],
    delta: int,
    ctx: _Ctx,
    allow_col_snps: bool,
    benign_idx: set[int],
    seed: int,
    *,
    threads: int = 1,
) -> tuple[str, int | None, ShadowHet, bool]:
    n_u = len(segment_units(parents[0], ctx.repeat_seqs, ctx.unit_bp)) + delta
    pm = build_parent_slippage_model(n_u, parents, delta, ctx.unit_bp, ctx.repeat_seqs)
    ok, ex = _matches_parent(draft_cons, parents, delta, ctx.unit_bp, ctx.repeat_dict)
    v_cons, drift = draft_cons, False
    if not ok or ex is None:
        ok_p, t_best, p_ex = match_polyclonal_template(
            draft_cons,
            parents,
            delta,
            ctx.unit_bp,
            ctx.repeat_dict,
            ctx.repeat_seqs,
            pm,
            lambda c, ps: _matches_parent(c, ps, delta, ctx.unit_bp, ctx.repeat_dict),
        )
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
        seed_offset=seed,
        threads=threads,
    )
    return v_cons, ex if ok else None, het, drift


def _flag_flank_subclones(
    model: LengthModel,
    spans: Sequence[SpanRead],
    claimed: set[int],
    cached: dict[int, list[str]],
    ctx: _Ctx,
    backend: PoaBackend | None,
    *,
    threads: int = 1,
) -> None:
    tol_bp, u_bp = SLIPPAGE_OFFSET_TOL_UNITS * ctx.unit_bp, ctx.unit_bp
    avail = [sp for sp in spans if id(sp) not in claimed] if claimed else spans
    cls_cache: dict[str, dict[str, Any]] = {}
    for p_idx, parent in enumerate(model.peaks):
        min_b = max(
            ctx.settings.min_peak_reads, int(FLANK_SUBCLONE_MIN_PARENT_FRAC * parent.support)
        )
        near_n = sum(0.35 * u_bp <= abs(sp.length - parent.center_bp) <= 1.8 * u_bp for sp in avail)
        if near_n < min_b:
            continue
        backend = backend or get_backend(ctx.settings.poa_backend)
        if not (
            parents := _parent_consensuses_for(
                p_idx, parent, claimed, cached, ctx.settings, backend, threads=threads
            )
        ):
            continue
        ref_bp = float(len(parents[0]))
        p_centers = [ref_bp if i == p_idx else q.center_bp for i, q in enumerate(model.peaks)]
        n_p, n_m = (
            sum(m.strand == "+" for m in parent.members),
            sum(m.strand == "-" for m in parent.members),
        )
        dual = min(n_p, n_m) >= ctx.settings.hp_min_strand_reads
        benign_idx: set[int] = set()
        if ctx.repeat_dict is not None:
            for pc in parents:
                muts = cls_cache.setdefault(pc, classify_sequence(pc, ctx.repeat_dict)).get(
                    "mutations_detected", []
                )
                benign_idx.update(
                    m["repeat_index"]
                    for m in muts
                    if m.get("mutation_type") == "benign_inframe"
                    and isinstance(m.get("repeat_index"), int)
                )
        for delta in FLANK_SUBCLONE_OFFSETS:
            band_c = ref_bp + delta * u_bp
            has_pk = any(abs(q.center_bp - band_c) <= tol_bp for q in model.peaks)
            has_rej = any(
                (r.get("reason") in GATE_RELEVANT_REJECTIONS or r.get("reason") == SLIPPAGE_REASON)
                and abs(float(r["center_bp"]) - band_c) <= tol_bp
                for r in model.rejected
            )
            b_reads = [] if (has_pk or has_rej) else ctx.core(band_c, model.peaks, avail, p_centers)
            has_both = any(s.strand == "+" for s in b_reads) and any(
                s.strand == "-" for s in b_reads
            )
            if len(b_reads) < min_b or (dual and not has_both):
                continue
            seed = 2000 + p_idx * 10 + abs(delta)
            b_cons, _ = _draft_and_polish(
                b_reads, ctx.settings, backend, seed_offset=seed, threads=threads
            )
            if all(abs((len(b_cons) - len(pc)) - delta * u_bp) > u_bp // 2 for pc in parents):
                continue
            v_cons, _, het, _ = _verify_reads(
                b_cons, b_reads, parents, delta, ctx, True, benign_idx, seed, threads=threads
            )
            if _flank_band_flagged(v_cons, parents, ctx.repeat_dict, cls_cache, het, benign_idx):
                model.rejected.append(
                    {
                        "center_bp": round(band_c, 1),
                        "units": round(band_c / u_bp),
                        "support": len(b_reads),
                        "reason": "support_below_threshold",
                        "flank_subclone": True,
                        "parent_units": round(ref_bp / u_bp),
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
    run_flank_check: bool = True,
    threads: int = 1,
) -> SlippageCall:
    if not model.peaks:
        return SlippageCall([], 0, [])
    r_seqs = {s.upper() for s in repeat_dict.repeats.values()} if repeat_dict else None
    k_ev = known_event_sites(repeat_dict, settings) if repeat_dict else KnownEventSites()
    ctx = _Ctx(settings, unit_bp, repeat_dict, r_seqs, k_ev)
    claimed = {id(sp) for sp in model.slippage_products} if refresh else set()
    v_m1: dict[int, int] = {}
    if refresh:
        model.rejected[:] = [r for r in model.rejected if not r.get("flank_subclone")]
        for r in model.rejected:
            if (
                r.get("reason") == SLIPPAGE_REASON
                and r.get("delta_units") == -1
                and (m := _candidate_parent(float(r["center_bp"]), model.peaks, unit_bp))
                is not None
            ):
                n_c = len(ctx.core(float(r["center_bp"]), model.peaks, spans))
                v_m1[m[0]] = max(v_m1.get(m[0], 0), n_c)
    cached = {idx: list(seqs) for idx, seqs in (parent_consensuses or {}).items()}
    entries: list[dict[str, Any]] = []
    all_reads: list[SpanRead] = []
    b_half, c_min = SLIPPAGE_CORE_HALF_UNITS * unit_bp, settings.slippage_min_concordance
    if settings.slippage_recognition and model.rejected:
        top_s = max(p.support for p in model.peaks)
        order = {d: i for i, d in enumerate(SLIPPAGE_OFFSETS)}
        elig = [
            (m[0], m[1], e)
            for e in model.rejected
            if e.get("reason") == "support_below_threshold"
            and not smear_guarded(int(e["support"]), top_s, settings)
            and (m := _candidate_parent(float(e["center_bp"]), model.peaks, unit_bp)) is not None
        ]
        by_pd: dict[tuple[int, int], list[dict[str, Any]]] = {}
        for p, d, e in elig:
            by_pd.setdefault((p, d), []).append(e)
        elig.sort(key=lambda item: (item[0], order[item[1]], float(item[2]["center_bp"])))
        for p_idx, delta, entry in elig:
            parent = model.peaks[p_idx]
            core = [
                sp
                for sp in ctx.core(float(entry["center_bp"]), model.peaks, spans)
                if id(sp) not in claimed
            ]
            if (
                len(core) < SLIPPAGE_MIN_VERIFY_READS
                or len(core) > _cap_for_delta(delta, settings) * parent.support
            ):
                continue
            m1_entries = by_pd.get((p_idx, -1), [])
            m1_miss = bool(m1_entries) and (
                any(e.get("reason") != SLIPPAGE_REASON for e in m1_entries)
                or len(core) > v_m1.get(p_idx, -1)
            )
            m1_band = sum(abs(sp.length - (parent.center_bp - unit_bp)) <= b_half for sp in spans)
            if delta == -2 and (m1_miss or len(core) > m1_band):
                continue
            c_ids, p_min = {id(sp) for sp in core}, settings.min_peak_reads
            if any(
                pk.members
                and sum(id(m) not in claimed and id(m) not in c_ids for m in pk.members) < p_min
                for pk in model.peaks
            ):
                continue
            backend = backend or get_backend(settings.poa_backend)
            parents = _parent_consensuses_for(
                p_idx, parent, claimed | c_ids, cached, settings, backend, b_half, threads=threads
            )
            if not parents:
                continue
            seed = 1000 + p_idx * 10 + abs(delta)
            sh_c, smp = _draft_and_polish(
                core, settings, backend, seed_offset=seed, threads=threads
            )
            seqs_s = [sp.seq for sp in smp]
            if (conc := consensus_concordance(sh_c, seqs_s, None, threads=threads)) < c_min:
                continue
            v_cons, ex, het, drift = _verify_reads(
                sh_c, core, parents, delta, ctx, False, set(), seed, threads=threads
            )
            if (
                ex is None
                or het.flagged
                or (
                    drift
                    and (conc := consensus_concordance(v_cons, seqs_s, None, threads=threads))
                    < c_min
                )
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
                v_m1[p_idx] = max(v_m1.get(p_idx, 0), len(core))
            all_reads.extend(core)
            claimed.update(c_ids)
            entries.append(dict(entry))
        if all_reads:
            model.unassigned = [sp for sp in model.unassigned if id(sp) not in claimed]
            model.short_products = [sp for sp in model.short_products if id(sp) not in claimed]
            for pk in model.peaks:
                if pk.members and len(
                    kept := [s for s in pk.members if id(s) not in claimed]
                ) != len(pk.members):
                    pk.members, pk.support = kept, len(kept)
            model.slippage_products.extend(all_reads)
    if run_flank_check:
        _flag_flank_subclones(model, spans, claimed, cached, ctx, backend, threads=threads)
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
    run_flank_check: bool = True,
    threads: int = 1,
) -> SlippageCall:
    """Structurally verify and relabel whole-unit PCR slippage shadow peaks in ``model``."""
    return _run_slippage_verification(
        model,
        spans,
        settings,
        unit_bp,
        repeat_dict,
        parent_consensuses,
        backend,
        refresh=False,
        run_flank_check=run_flank_check,
        threads=threads,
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
    run_flank_check: bool = True,
    threads: int = 1,
) -> SlippageCall:
    """Re-run parent-relative slippage verification using post-phase/post-polish parent consensuses."""
    return _run_slippage_verification(
        model,
        spans,
        settings,
        unit_bp,
        repeat_dict,
        parent_consensuses,
        backend,
        refresh=True,
        run_flank_check=run_flank_check,
        threads=threads,
    )
