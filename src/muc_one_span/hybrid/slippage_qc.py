"""Single-pass shadow and flank-band heterogeneity QC for PCR slippage verification.

Reuses ``phase_sites.features(..., clean=..., impure=...)``, ``hybrid.stats``, and
strand-aware ``run_minor.run_minor_sites`` over up to ``phase_max_site_reads`` reads to
detect stacked pathogenic mosaics while recognising parent-derived repeat shifts and
inherited parent homopolymer runs (``ParentSlippageModel``).
"""

from __future__ import annotations

import random
import statistics
from bisect import bisect_right
from collections import Counter, defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, NamedTuple

from muc_one_span.hybrid.align import Columns, edit_distance
from muc_one_span.hybrid.known_events import KnownEventSites
from muc_one_span.hybrid.phase_sites import Site, features, site_counts
from muc_one_span.hybrid.polish import _runs
from muc_one_span.hybrid.run_minor import CLEAN, length_aware_share_bound, run_minor_sites
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.hybrid.stats import (
    PooledLooRates,
    binom_upper_tail,
    clean_run_excess_hits,
    col_candidate_minor,
    effective_shadow_settings,
    expected_run_lens_map,
    gap_cols,
    impure_group_excess_hits,
    inherited_long_window_excess,
    ins_carrier_info,
    minor_read_floor,
    pooled_loo_bg,
    shifted_bonf_cutoff,
    shifted_clean_run_candidates,
    tail_p1_background,
    unparented_run_minor_sites,
)
from muc_one_span.muc1_fs import segment_vntr_unit_bounds
from muc_one_span.settings import HybridSettings

_binom_upper_tail = binom_upper_tail
_pooled_loo_bg = pooled_loo_bg

SLIPPAGE_MIN_VERIFY_READS = 3
SLIPPAGE_SMALL_SHADOW_MAX = 20
SLIPPAGE_RELAX_ALPHA_MIN_READS = 30
SLIPPAGE_RUN_MINOR_MIN_RATIO = 2.5
SLIPPAGE_RUN_MINOR_STRONG_RATIO = 5.0
SLIPPAGE_RUN_MINOR_ALPHA = 0.05
SLIPPAGE_BINOM_ALPHA = 0.01
SLIPPAGE_SMALL_SHIFTED_BINOM_MAX = 0.0005
_PARENT_UNIT_MAX_EDITS = 3
_PARENT_UNIT_SAMPLE_CAP = 30
_UNIT_PAD_BP = 5
_UNIT_TAIL_EXCLUDE_BP = 10
_UNIT_TAIL_MIN_LEN_BP = 30


class ShadowHet(NamedTuple):
    """Heterogeneity verdict over a shadow or flank read group."""

    col_hits: int
    flagged: bool


@dataclass(frozen=True)
class ParentSlippageModel:
    """Parent-derived allowed unit sequences and inherited long-HP shift windows."""

    allowed_units: dict[int, frozenset[str]]
    inherited_long_windows: tuple[tuple[int, int, int, int], ...]


@dataclass(frozen=True)
class _BandCtx:
    """Shared read-table context passed across shifted-band heterogeneity helpers."""

    cons: str
    seqs: Sequence[str]
    projs: Sequence[Columns]
    strands: list[str]
    feats: list[dict[Site, Any]]
    counts: dict[Site, Counter[Any]]
    meta: dict[Site, tuple[str, int]]
    clean: list[dict[Site, int]]
    impure: list[dict[Site, int]]
    settings: HybridSettings
    unit_bp: int
    known: KnownEventSites
    bounds: list[int]
    benign_repeats: set[int]
    parent_model: ParentSlippageModel | None
    expected_lens: dict[Site, frozenset[int]]

    def near_benign(self, pos: int) -> bool:
        if self.parent_model is not None or not self.benign_repeats:
            return False
        rep = max(1, bisect_right(self.bounds, pos))
        return any(abs(rep - bi) <= 1 for bi in self.benign_repeats)

    def window_hit(self) -> bool:
        if self.parent_model is None or not (wins := self.parent_model.inherited_long_windows):
            return False
        units, extra = {s: _unit_idx(self.bounds, s[1]) for s in self.meta}, {}
        for lo_w, hi_w, _, _ in wins:
            for u in range(lo_w, min(hi_w + 1, len(self.bounds) - 1)):
                lo, hi = self.bounds[u], self.bounds[u + 1]
                extra[u] = {
                    i
                    for i, p in enumerate(self.projs)
                    if p.covers(lo, hi)
                    and any(b == "C" for _, _, b in _runs(self.seqs[i][p.t2q[lo] : p.t2q[hi]], 8))
                }
        return inherited_long_window_excess(
            wins,
            units,
            self.meta,
            self.clean,
            self.expected_lens,
            self.settings,
            extra_long_reads=extra,
        )

    def delta(self, pos: int, idxs: Sequence[int], *, exclude_tail: bool = False) -> int:
        return _med_carrier_unit_delta(self, pos, idxs, exclude_tail=exclude_tail)

    def parent_match(self, pos: int, idxs: Sequence[int]) -> bool:
        return _parent_unit_match(self, pos, idxs)


def _unit_idx(bounds: list[int], pos: int) -> int:
    return max(0, min(len(bounds) - 2, bisect_right(bounds, pos) - 1))


def unit_bounds(seq: str, repeat_seqs: set[str] | None, unit_bp: int) -> list[int]:
    """Segment ``seq`` into repeat-unit boundaries via ``segment_vntr_unit_bounds``."""
    bounds = (
        segment_vntr_unit_bounds(seq, repeat_seqs, unit_len=unit_bp)
        if repeat_seqs
        else list(range(0, len(seq) + 1, unit_bp))
    )
    if not bounds or bounds[-1] != len(seq):
        bounds.append(len(seq))
    return bounds


def _run_span_bounds(
    proj: Columns,
    st: int,
    en: int,
    left_run_base: str | None = None,
    right_run_base: str | None = None,
) -> tuple[int, int]:
    """Read slice ``(left, right)`` spanning consensus run ``[st, en)``, excluding adjacent stutter."""
    left = proj.t2q[st - 1] + 1 if st > 0 else proj.t2q[st]
    if left_run_base and st > 0:
        ins_st = proj.ins.get(st, "")
        left += len(ins_st) - len(ins_st.lstrip(left_run_base))
    right = proj.t2q[en]
    if right_run_base:
        ins_en = proj.ins.get(en, "")
        right -= len(ins_en) - len(ins_en.rstrip(right_run_base))
    return left, max(left, right)


def _clean_run_excess(
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    wide_only_above: int | None = None,
    binom_cutoff: float | None = None,
    expected_lens: dict[Site, frozenset[int]] | None = None,
    strands: list[str] | None = None,
    check_modal_drift: bool = False,
) -> list[tuple[Site, int, int, float, float]]:
    """Return ``(site, ref_len, obs_len, rate, bg)`` for clean minors exceeding pooled LOO peers."""

    def _share(s: Site, r: int, o: int) -> float | None:
        assert strands is not None
        return length_aware_share_bound(
            clean, strands, meta, s, (r, o), SLIPPAGE_RUN_MINOR_ALPHA, settings
        )

    return clean_run_excess_hits(
        meta,
        clean,
        settings,
        wide_only_above=wide_only_above,
        binom_cutoff=binom_cutoff,
        expected_lens=expected_lens,
        share_bound_fn=None if strands is None else _share,
        check_modal_drift=check_modal_drift,
    )


def _impure_run_excess(
    cons_len: int,
    seqs: Sequence[str],
    projs: Sequence[Columns],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    impure: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    positive_only: bool = False,
    binom_cutoff: float | None = None,
) -> list[tuple[Site, list[int]]]:
    """Return ``(site, idxs)`` for signature-grouped impure frameshifts exceeding pooled LOO peers."""
    clean_totals, raw_impure = (
        Counter(s for r in clean for s in r),
        Counter(s for r in impure for s in r),
    )
    run_before, run_after = (
        {st: b for (_k, st), (b, _rl) in meta.items()},
        {st + rl: b for (_k, st), (b, rl) in meta.items()},
    )
    site_groups: dict[Site, dict[tuple[int, str], list[int]]] = {}
    b_totals: dict[Site, int] = {}
    rates = PooledLooRates()
    for site, (base, ref_len) in meta.items():
        if (b_tot := clean_totals.get(site, 0) + raw_impure.get(site, 0)) <= 0:
            continue
        b_totals[site] = b_tot
        rates.add_class(base, ref_len, b_tot)
        st, en = site[1], site[1] + ref_len
        if raw_impure.get(site, 0) == 0 or st == 0 or en >= cons_len:
            continue
        groups: dict[tuple[int, str], list[int]] = defaultdict(list)
        for i, row in enumerate(impure):
            if site in row and projs[i].covers(st, en):
                left, right = _run_span_bounds(
                    projs[i], st, en, run_after.get(st), run_before.get(en)
                )
                if ((span := right - left) - ref_len) % 3 != 0 and (
                    nr := "".join(ch for ch in seqs[i][left:right] if ch != base)
                ):
                    groups[(1 if span > ref_len else -1, nr)].append(i)
        if groups:
            site_groups[site] = groups
            for sig, idxs in groups.items():
                rates.add_obs(base, ref_len, sig, len(idxs))
    return impure_group_excess_hits(
        meta,
        b_totals,
        site_groups,
        rates,
        settings,
        positive_only=positive_only,
        binom_cutoff=binom_cutoff,
    )


def _parent_unit_match(ctx: _BandCtx, pos: int, carrier_idxs: Sequence[int]) -> bool:
    """True when carrier reads' whole unit at ``pos`` matches an alternate parent unit."""
    if ctx.parent_model is None:
        return False
    r_idx = _unit_idx(ctx.bounds, pos)
    if not (allowed := ctx.parent_model.allowed_units.get(r_idx)):
        return False
    u_lo, u_hi = ctx.bounds[r_idx], ctx.bounds[r_idx + 1]
    cons_unit = ctx.cons[u_lo:u_hi]
    if not (alt_cands := [u for u in allowed if u != cons_unit]):
        return False
    d_cand, d_cons, r_lens, r_units = [], [], [], []
    by_st: dict[str, list[int]] = {"+": [], "-": []}
    for i in carrier_idxs:
        if ctx.projs[i].covers(u_lo, u_hi):
            r_unit = ctx.seqs[i][ctx.projs[i].t2q[u_lo] : ctx.projs[i].t2q[u_hi]]
            r_units.append(r_unit)
            r_lens.append(len(r_unit))
            if (st := ctx.strands[i]) in by_st:
                by_st[st].append(len(r_unit))
            d_cand.append(min(edit_distance(r_unit, cand) for cand in alt_cands))
            d_cons.append(edit_distance(r_unit, cons_unit))
            if len(d_cand) >= _PARENT_UNIT_SAMPLE_CAP:
                break
    if not d_cand:
        return False
    best_cand = min(
        alt_cands, key=lambda c: statistics.fmean(edit_distance(ru, c) for ru in r_units)
    )
    c_len = len(best_cand)
    if len(by_st["+"]) >= 3 and len(by_st["-"]) >= 3:
        mp, mm = statistics.median(by_st["+"]), statistics.median(by_st["-"])
        len_ok = min(mp, mm) <= c_len + 0.5 and max(mp, mm) >= c_len - 1.5
    else:
        len_ok = c_len - 1.5 <= statistics.median(r_lens) <= c_len + 0.5
    if not len_ok:
        return False
    cand_has_c8 = any(b == "C" for _, _, b in _runs(best_cand, 8))
    if not cand_has_c8 and sum(
        any(b == "C" for _, _, b in _runs(ru, 8)) for ru in r_units
    ) * 4 >= len(r_units):
        return False
    return statistics.median(d_cand) <= _PARENT_UNIT_MAX_EDITS and statistics.fmean(
        d_cand
    ) < statistics.fmean(d_cons)


def _med_carrier_unit_delta(
    ctx: _BandCtx, pos: int, idxs: Sequence[int], *, exclude_tail: bool = False
) -> int:
    u_idx = _unit_idx(ctx.bounds, pos)
    u_lo, u_hi = ctx.bounds[u_idx], ctx.bounds[u_idx + 1]
    if exclude_tail and u_hi - u_lo >= _UNIT_TAIL_MIN_LEN_BP and pos < u_hi - _UNIT_TAIL_EXCLUDE_BP:
        u_hi -= _UNIT_TAIL_EXCLUDE_BP
    pad_lo = max(0, u_lo - _UNIT_PAD_BP) if pos <= u_lo + 1 else u_lo
    pad_hi = min(len(ctx.cons), u_hi + _UNIT_PAD_BP) if pos >= u_hi - 1 else u_hi
    extra, c_set = (u_lo - pad_lo) + (pad_hi - u_hi), set(idxs)
    c_spans: list[int] = []
    nc_spans: list[int] = []
    for i, proj in enumerate(ctx.projs):
        if proj.covers(pad_lo, pad_hi):
            (c_spans if i in c_set else nc_spans).append(
                (proj.t2q[pad_hi] - proj.t2q[pad_lo]) - extra
            )
    if not c_spans:
        return 0
    c_med = statistics.median(c_spans)
    if not exclude_tail and u_hi - u_lo < ctx.unit_bp and round(c_med) == ctx.unit_bp:
        return 0
    return round(c_med - (statistics.median(nc_spans) if nc_spans else float(u_hi - u_lo)))


def _shifted_ins_del_hit(ctx: _BandCtx) -> bool:
    tail_p1_bg = tail_p1_background(ctx.meta, ctx.clean)
    bonf_tail = SLIPPAGE_BINOM_ALPHA / max(1, len(ctx.bounds) - 1)
    del_cols = gap_cols(ctx.counts, ctx.settings, SLIPPAGE_MIN_VERIFY_READS)
    for (kind, pos), c in ctx.counts.items():
        if (tot := sum(c.values())) < SLIPPAGE_MIN_VERIFY_READS:
            continue
        floor = minor_read_floor(tot, ctx.settings)
        if kind == "ins" and tot - c.get("", 0) >= floor:
            if (info := ins_carrier_info(ctx.feats, c, pos, floor)) is None:
                continue
            top_val, idxs = info
            delta = ctx.delta(pos, idxs)
            if delta > 0 and delta % 3 != 0 and not ctx.near_benign(pos):
                u_idx = _unit_idx(ctx.bounds, pos)
                at_tail = pos <= ctx.bounds[u_idx] + 1 or pos >= ctx.bounds[u_idx + 1] - 2
                if (
                    at_tail
                    and top_val.strip("C") == ""
                    and delta <= 3
                    and tail_p1_bg > 0.0
                    and binom_upper_tail(len(idxs), tot, tail_p1_bg) > bonf_tail
                ):
                    continue
                if not ctx.parent_match(pos, idxs):
                    return True
        elif kind == "col" and pos in del_cols:
            idxs = [i for i, row in enumerate(ctx.feats) if row.get(("col", pos)) == "-"]
            delta = ctx.delta(pos, idxs, exclude_tail=True)
            if (
                delta <= -2
                and delta % 3 != 0
                and (delta <= -4 or (pos - 1) in del_cols or (pos + 1) in del_cols)
                and not ctx.near_benign(pos)
            ):
                return True
    return False


def _shifted_band_frameshift_hit(ctx: _BandCtx) -> bool:
    """Detect frameshift mosaics inside a random-unit-shifted flank band via carrier unit delta."""
    if len(ctx.bounds) < 2:
        return False
    if _shifted_ins_del_hit(ctx):
        return True
    band_floor = minor_read_floor(len(ctx.clean), ctx.settings)
    bonf = shifted_bonf_cutoff(
        len(ctx.clean), len(ctx.meta), SLIPPAGE_SMALL_SHADOW_MAX, SLIPPAGE_SMALL_SHIFTED_BINOM_MAX
    )
    for site, idxs in _impure_run_excess(
        len(ctx.cons),
        ctx.seqs,
        ctx.projs,
        ctx.meta,
        ctx.clean,
        ctx.impure,
        ctx.settings,
        positive_only=True,
        binom_cutoff=bonf,
    ):
        if (
            len(idxs) >= band_floor
            and not ctx.near_benign(site[1])
            and ctx.delta(site[1], idxs) % 3 != 0
        ):
            return True
    rm_raw = run_minor_sites(ctx.clean, ctx.strands, ctx.meta, ctx.settings, ctx.known, impure=None)
    for entry in unparented_run_minor_sites(
        rm_raw, ctx.meta, ctx.clean, ctx.expected_lens, clean_tag=CLEAN
    ):
        if (
            entry["observation"] == CLEAN
            and entry["minor"] > entry["major"]
            and (entry["minor"] - entry["major"]) % 3 != 0
            and not ctx.near_benign(entry["site"][1])
        ):
            site = entry["site"]
            idxs = [i for i, row in enumerate(ctx.clean) if row.get(site) == entry["minor"]]
            if (delta := ctx.delta(site[1], idxs)) > 0 and delta % 3 != 0:
                return True

    def _share(s: Site, r: int, o: int) -> float | None:
        return length_aware_share_bound(
            ctx.clean,
            ctx.strands,
            ctx.meta,
            s,
            (r, o),
            ctx.settings.phase_run_minor_alpha,
            ctx.settings,
        )

    for site, idxs in shifted_clean_run_candidates(
        ctx.meta,
        ctx.clean,
        ctx.settings,
        binom_cutoff=bonf,
        expected_lens=ctx.expected_lens,
        share_bound_fn=_share,
        relax_alpha_min_reads=SLIPPAGE_RELAX_ALPHA_MIN_READS,
        strong_ratio=SLIPPAGE_RUN_MINOR_STRONG_RATIO,
    ):
        if (
            not ctx.near_benign(site[1])
            and (delta := ctx.delta(site[1], idxs)) > 0
            and delta % 3 != 0
        ):
            return True
    return ctx.window_hit()


def _scan_col_ins(ctx: _BandCtx) -> tuple[int, int, bool]:
    gap_af, g_cols = (
        ctx.settings.phase_gap_af_factor * ctx.settings.het_af_min,
        gap_cols(ctx.counts, ctx.settings, 1),
    )
    col_hits = unparented = 0
    ins_hit = False
    for (kind, pos), c in ctx.counts.items():
        if not (tot := sum(c.values())):
            continue
        req = minor_read_floor(tot, ctx.settings)
        if kind == "col":
            iso = (pos - 1) not in g_cols and (pos + 1) not in g_cols
            if (
                found := col_candidate_minor(
                    ctx.cons[pos], c, tot, req, ctx.settings.qc_residual_af, gap_af, iso
                )
            ) is not None:
                base, is_iso = found
                col_hits += 1
                idxs = [i for i, row in enumerate(ctx.feats) if row.get(("col", pos)) == base]
                if is_iso or base == "-" or not ctx.parent_match(pos, idxs):
                    unparented += 1
        elif (
            kind == "ins"
            and tot - c.get("", 0) >= req
            and (info := ins_carrier_info(ctx.feats, c, pos, req)) is not None
            and not ctx.parent_match(pos, info[1])
        ):
            ins_hit = True
    return col_hits, unparented, ins_hit


def shadow_heterogeneity(
    cons: str,
    reads: Sequence[SpanRead],
    settings: HybridSettings,
    unit_bp: int,
    *,
    known: KnownEventSites | None = None,
    repeat_seqs: set[str] | None = None,
    allow_col_snps: bool = False,
    benign_repeats: set[int] | None = None,
    parent_model: ParentSlippageModel | None = None,
    check_modal_drift: bool = False,
    seed_offset: int = 0,
) -> ShadowHet:
    """Single-pass heterogeneity check reusing ``phase_sites.features`` and ``run_minor_sites``."""
    if not reads:
        return ShadowHet(0, False)
    ordered = sorted(reads, key=lambda sp: (sp.name, sp.seq))
    cap = min(settings.phase_max_site_reads, len(ordered))
    sampled = (
        ordered
        if len(ordered) <= cap
        else random.Random(settings.seed + seed_offset).sample(ordered, cap)
    )
    seqs, strands = [sp.seq for sp in sampled], [sp.strand for sp in sampled]
    clean: list[dict[Site, int]] = []
    impure: list[dict[Site, int]] = []
    projs: list[Columns] = []
    feats, meta = features(cons, seqs, settings, clean=clean, impure=impure, projections=projs)
    counts, bounds = site_counts(feats), unit_bounds(cons, repeat_seqs, unit_bp)
    site_units = {s: _unit_idx(bounds, s[1]) for s in meta}
    expected_lens = (
        expected_run_lens_map(
            cons,
            bounds,
            site_units,
            meta,
            parent_model.allowed_units,
            settings.phase_run_min_len,
            _runs,
        )
        if parent_model is not None
        else {}
    )
    known_ev = known if known is not None else KnownEventSites()
    sh_settings = effective_shadow_settings(
        settings,
        len(sampled),
        len(meta),
        relax_min_reads=SLIPPAGE_RELAX_ALPHA_MIN_READS,
        relax_alpha=SLIPPAGE_RUN_MINOR_ALPHA,
    )
    ctx = _BandCtx(
        cons,
        seqs,
        projs,
        strands,
        feats,
        counts,
        meta,
        clean,
        impure,
        sh_settings,
        unit_bp,
        known_ev,
        bounds,
        benign_repeats or set(),
        parent_model,
        expected_lens,
    )
    col_hits, unparented, ins_hit = _scan_col_ins(ctx)
    if allow_col_snps and col_hits > 2:
        return ShadowHet(
            col_hits,
            len(sampled) >= SLIPPAGE_MIN_VERIFY_READS and _shifted_band_frameshift_hit(ctx),
        )
    if (not allow_col_snps and unparented > 0) or ins_hit:
        return ShadowHet(col_hits, True)
    if not meta:
        return ShadowHet(col_hits, False)
    if len(sampled) >= settings.phase_min_minor_reads:
        rm_raw = run_minor_sites(clean, strands, meta, sh_settings, known_ev, impure=impure)
        for rm in unparented_run_minor_sites(rm_raw, meta, clean, expected_lens, clean_tag=CLEAN):
            if rm["observation"] == CLEAN or not ctx.parent_match(
                rm["site"][1], [i for i, r in enumerate(impure) if rm["site"] in r]
            ):
                return ShadowHet(col_hits, True)
    if _clean_run_excess(
        meta,
        clean,
        settings,
        wide_only_above=SLIPPAGE_RELAX_ALPHA_MIN_READS,
        expected_lens=expected_lens,
        strands=strands,
        check_modal_drift=check_modal_drift,
    ):
        return ShadowHet(col_hits, True)
    for site, idxs in _impure_run_excess(len(cons), seqs, projs, meta, clean, impure, settings):
        if not ctx.parent_match(site[1], idxs):
            return ShadowHet(col_hits, True)
    return ShadowHet(col_hits, ctx.window_hit())
