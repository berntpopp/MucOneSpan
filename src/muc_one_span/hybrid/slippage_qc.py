"""Single-pass shadow and flank-band heterogeneity QC for PCR slippage verification."""

from __future__ import annotations

import math
import random
import statistics
from bisect import bisect_right
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any, NamedTuple

from muc_one_span.hybrid import stats as _stats
from muc_one_span.hybrid.align import Columns
from muc_one_span.hybrid.known_events import KnownEventSites
from muc_one_span.hybrid.phase_sites import Site, features
from muc_one_span.hybrid.run_minor import CLEAN, length_aware_share_bound, run_minor_sites
from muc_one_span.hybrid.slippage_parent import (
    ParentSlippageModel,
    _run_span_bounds,
    expected_run_lens_map,
    inherited_long_window_excess,
    parent_explained_run_obs,
    parent_unit_match,
    unit_bounds,
    unit_idx,
    unparented_run_minor_sites,
)
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.hybrid.stats import (
    _BINOM_ALPHA,
    _MIN_RUN_SITES_READS,
    _RUN_MINOR_MIN_RATIO,
    PooledLooRates,
    binom_rate_exceeds,
    minor_read_floor,
)
from muc_one_span.settings import HybridSettings

_binom_upper_tail = _stats.binom_upper_tail
_pooled_loo_bg = _stats.pooled_loo_bg

SLIPPAGE_MIN_VERIFY_READS = 3
SLIPPAGE_SMALL_SHADOW_MAX = 20
SLIPPAGE_RUN_MINOR_MIN_RATIO = 2.5
SLIPPAGE_RUN_MINOR_STRONG_RATIO = 5.0
SLIPPAGE_RUN_MINOR_ALPHA = 0.05
SLIPPAGE_BINOM_ALPHA = 0.01
SLIPPAGE_SMALL_SHIFTED_BINOM_MAX = 0.0005
_ISOLATED_LONG_RUN_MIN_LEN = 8
_P1_AF_MIN = 0.10
_P1_RARE_AF_MIN = 0.08
_P1_LONG_RUN_MIN_LEN = 7
_P1_MIN_PEER_RUNS = 5
_LOW_STUTTER_BG_MAX = 0.02
_UNIT_PAD_BP = 5
_UNIT_TAIL_EXCLUDE_BP = 10
_UNIT_TAIL_MIN_LEN_BP = 30


class ShadowHet(NamedTuple):
    """Heterogeneity verdict over a shadow or flank read group."""

    col_hits: int
    flagged: bool


@dataclass(frozen=True)
class _BandCtx:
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
    benign: set[int]
    pm: ParentSlippageModel | None
    exp: dict[Site, frozenset[int]]


def _near_benign(ctx: _BandCtx, pos: int) -> bool:
    if ctx.pm is not None or not ctx.benign:
        return False
    rep = max(1, bisect_right(ctx.bounds, pos))
    return any(abs(rep - bi) <= 1 for bi in ctx.benign)


def _pmatch(ctx: _BandCtx, pos: int, idxs: Sequence[int]) -> bool:
    b, pm = ctx.bounds, ctx.pm
    return parent_unit_match(ctx.cons, ctx.seqs, ctx.projs, ctx.strands, b, pm, pos, idxs)


def _delta(ctx: _BandCtx, pos: int, idxs: Sequence[int], *, exclude_tail: bool = False) -> int:
    r = unit_idx(ctx.bounds, pos)
    u_lo, u_hi = ctx.bounds[r], ctx.bounds[r + 1]
    ex_tail = exclude_tail and (u_hi - u_lo) >= _UNIT_TAIL_MIN_LEN_BP
    if ex_tail and pos < u_hi - _UNIT_TAIL_EXCLUDE_BP:
        u_hi -= _UNIT_TAIL_EXCLUDE_BP
    p_lo = max(0, u_lo - _UNIT_PAD_BP) if pos <= u_lo + 1 else u_lo
    p_hi = min(len(ctx.cons), u_hi + _UNIT_PAD_BP) if pos >= u_hi - 1 else u_hi
    ex = (u_lo - p_lo) + (p_hi - u_hi)
    c_set = set(idxs)
    cs: list[int] = []
    ncs: list[int] = []
    for i, p in enumerate(ctx.projs):
        if p.covers(p_lo, p_hi):
            (cs if i in c_set else ncs).append((p.t2q[p_hi] - p.t2q[p_lo]) - ex)
    if not cs:
        return 0
    c_med = statistics.median(cs)
    if not exclude_tail and u_hi - u_lo < ctx.unit_bp and round(c_med) == ctx.unit_bp:
        return 0
    ref_med = statistics.median(ncs) if ncs else float(u_hi - u_lo)
    return round(c_med - ref_med)


def _build_loo(
    meta: Mapping[Site, tuple[str, int]],
    rows: Sequence[Mapping[Site, int]],
    exp_map: Mapping[Site, frozenset[int]] | None,
) -> tuple[PooledLooRates, dict[Site, tuple[str, int, int, Counter[int]]]]:
    rates, per_site = PooledLooRates(), {}
    for site, (base, rl) in meta.items():
        obs = Counter(row[site] for row in rows if site in row)
        if (tot := sum(obs.values())) <= 0:
            continue
        rates.add_class(base, rl, tot)
        exp, per_site[site] = exp_map.get(site) if exp_map else None, (base, rl, tot, obs)
        for ol, cnt in obs.items():
            if ol != rl and not (
                exp and parent_explained_run_obs(ol, exp, base, rl, wide_c_tol=True)
            ):
                rates.add_obs(base, rl, ol - rl, cnt)
                if abs(ol - rl) > 1:
                    rates.add_obs(base, rl, ("wide", 1 if ol > rl else -1), cnt)
    return rates, per_site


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
    """Return ``(site, ref_len, obs_len, rate, bg)`` for clean minors exceeding LOO peers."""
    if not meta or not clean:
        return []
    rates, per_site = _build_loo(meta, clean, expected_lens)
    st_loo: dict[str, Any] | None = None
    wide_only = wide_only_above is not None and len(clean) >= wide_only_above
    bonf = binom_cutoff if binom_cutoff is not None else _BINOM_ALPHA / len(meta)
    hits: list[tuple[Site, int, int, float, float]] = []
    for site, (base, rl, c_tot, obs) in per_site.items():
        n_cls = rates.cls_runs[(base, rl)]
        exp = expected_lens.get(site) if expected_lens else None
        modal = max(obs, key=lambda ln: (obs[ln], -abs(ln - rl))) if check_modal_drift else None
        floor = minor_read_floor(c_tot, settings)
        wide: dict[int, list[tuple[int, int]]] = {1: [], -1: []}
        for ol, cnt in obs.items():
            if ol == rl or (exp and parent_explained_run_obs(ol, exp, base, rl, wide_c_tol=True)):
                continue
            d, is_mod = ol - rl, check_modal_drift and ol == modal
            if wide_only and abs(d) > 1 and not is_mod:
                wide[1 if d > 0 else -1].append((ol, cnt))
                continue
            is_p1 = d > 0 and d % 3 == 1
            bg = rates.bg(base, rl, d, cnt, c_tot) if is_p1 else 0.0
            ok_cls = rl >= _P1_LONG_RUN_MIN_LEN and n_cls >= _P1_MIN_PEER_RUNS
            low_p1 = is_p1 and ok_cls and bg < _LOW_STUTTER_BG_MAX
            af = _P1_RARE_AF_MIN if low_p1 else (_P1_AF_MIN if is_p1 else settings.het_af_min)
            eff_f = max(_MIN_RUN_SITES_READS, math.ceil(af * c_tot)) if is_p1 else floor
            low_n = cnt < eff_f or (n_cls < 2 and rl > _ISOLATED_LONG_RUN_MIN_LEN and d < 0)
            if (wide_only and not is_p1 and not is_mod) or low_n:
                continue
            if not is_p1:
                bg = rates.bg(base, rl, d, cnt, c_tot)
            bonf_p = SLIPPAGE_RUN_MINOR_ALPHA / n_cls if binom_cutoff is None and low_p1 else bonf
            ok = binom_rate_exceeds(cnt, c_tot, bg, _RUN_MINOR_MIN_RATIO, af, bonf_p)
            if not ok and is_p1 and n_cls >= 2 and strands and len(strands) == len(clean) >= 30:
                if st_loo is None:
                    st_loo = {
                        st: _build_loo(
                            meta,
                            [r for s, r in zip(strands, clean, strict=True) if s == st],
                            expected_lens,
                        )
                        for st in ("+", "-")
                    }
                st_b = (SLIPPAGE_RUN_MINOR_ALPHA / 2) / n_cls
                f_min, f_def = _MIN_RUN_SITES_READS, settings.phase_min_minor_reads
                min_r = f_min if rl >= _P1_LONG_RUN_MIN_LEN else f_def
                for sr, sp in st_loo.values():
                    if site in sp and (t_s := sp[site][2]) >= 15:
                        c_s = sp[site][3].get(ol, 0)
                        req_s = max(min_r, math.ceil(_P1_AF_MIN * t_s))
                        bg_s = sr.bg(base, rl, d, c_s, t_s)
                        if c_s >= req_s and binom_rate_exceeds(
                            c_s, t_s, bg_s, _RUN_MINOR_MIN_RATIO, _P1_AF_MIN, st_b
                        ):
                            ok, bg = True, bg_s
                            break
            if ok:
                hits.append((site, rl, ol, cnt / c_tot, bg))
        for sign, items in wide.items():
            if not items or (n_cls < 2 and rl > _ISOLATED_LONG_RUN_MIN_LEN and sign < 0):
                continue
            cnt = sum(c for _, c in items)
            bg = rates.bg(base, rl, ("wide", sign), cnt, c_tot)
            req_w = min(floor, settings.phase_min_minor_reads)
            if cnt >= req_w and binom_rate_exceeds(cnt, c_tot, bg, _RUN_MINOR_MIN_RATIO, 0.0, bonf):
                top_ol = max(items, key=lambda kv: (kv[1], -abs(kv[0] - rl)))[0]
                hits.append((site, rl, top_ol, cnt / c_tot, bg))
    return hits


def _impure_run_excess(
    cons_len: int,
    seqs: Sequence[str],
    projs: Sequence[Columns],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    impure: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    cons: str = "",
    positive_only: bool = False,
    binom_cutoff: float | None = None,
) -> list[tuple[Site, list[int]]]:
    """Return ``(site, carrier_idxs)`` for impure frameshift groups exceeding LOO peer rate."""
    if not meta:
        return []
    c_tot, r_imp = Counter(k for r in clean for k in r), Counter(k for r in impure for k in r)
    ra = {st: b for (_, st), (b, _) in meta.items()}
    rb_m = {st + rl: b for (_, st), (b, rl) in meta.items()}
    b_tots, site_groups, rates = {}, {}, PooledLooRates()
    for site, (base, rl) in meta.items():
        if (b_tot := c_tot.get(site, 0) + r_imp.get(site, 0)) <= 0:
            continue
        b_tots[site] = b_tot
        rates.add_class(base, rl, b_tot)
        st, en = site[1], site[1] + rl
        if r_imp.get(site, 0) == 0 or st == 0 or en >= cons_len:
            continue
        groups: dict[tuple[int, str], list[int]] = defaultdict(list)
        for i, row in enumerate(impure):
            if site in row and projs[i].covers(st, en):
                left, right = _run_span_bounds(projs[i], st, en, ra.get(st), rb_m.get(en))
                sl = seqs[i][left:right]
                if st > 0 and cons and cons[st - 1] != base and sl.startswith(cons[st - 1]):
                    sl = sl.lstrip(cons[st - 1])
                if ((sp := len(sl)) - rl) % 3 != 0 and (nr := "".join(c for c in sl if c != base)):
                    groups[((sp - rl) % 3, nr)].append(i)
        if groups:
            site_groups[site] = groups
            for sig, idxs in groups.items():
                rates.add_obs(base, rl, sig, len(idxs))
    bonf = binom_cutoff if binom_cutoff is not None else _BINOM_ALPHA / len(meta)
    hits: list[tuple[Site, list[int]]] = []
    for site, groups in site_groups.items():
        base, rl, b_tot = *meta[site], b_tots[site]
        f_std = minor_read_floor(b_tot, settings)
        f_p1 = max(_MIN_RUN_SITES_READS, math.ceil(_P1_RARE_AF_MIN * b_tot))
        for (m3, nr), idxs in groups.items():
            req, af = (f_p1, _P1_RARE_AF_MIN) if m3 == 1 else (f_std, settings.het_af_min)
            bg = rates.bg(base, rl, (m3, nr), len(idxs), b_tot)
            ok_g = not (positive_only and m3 != 1) and len(idxs) >= req
            if ok_g and binom_rate_exceeds(len(idxs), b_tot, bg, _RUN_MINOR_MIN_RATIO, af, bonf):
                hits.append((site, idxs))
    return hits


def _tail_p1_bg(ctx: _BandCtx) -> float:
    t_cnt = t_tot = 0
    for s, (b, rl) in ctx.meta.items():
        if b == "C" and rl >= 6:
            exp = ctx.exp.get(s) if ctx.exp else None
            for row in ctx.clean:
                if (obs := row.get(s)) is not None:
                    t_tot += 1
                    is_exp = exp and parent_explained_run_obs(obs, exp, "C", rl, wide_c_tol=True)
                    if obs - rl == 1 and not is_exp:
                        t_cnt += 1
    return (t_cnt + 0.5) / (t_tot + 1.0) if t_tot > 0 else 0.0


def _shifted_band_frameshift_hit(ctx: _BandCtx) -> bool:
    s_set, tail_bg = ctx.settings, _tail_p1_bg(ctx)
    bonf_t = SLIPPAGE_BINOM_ALPHA / max(1, len(ctx.bounds) - 1)
    del_cols = {
        p
        for (k, p), c in ctx.counts.items()
        if k == "col"
        and (t := sum(c.values())) >= SLIPPAGE_MIN_VERIFY_READS
        and c.get("-", 0) >= minor_read_floor(t, s_set)
    }
    for (k, pos), c in ctx.counts.items():
        if (tot := sum(c.values())) < SLIPPAGE_MIN_VERIFY_READS:
            continue
        floor = minor_read_floor(tot, s_set)
        if k == "ins" and tot - c.get("", 0) >= floor:
            ne = [(v, n) for v, n in c.items() if v]
            top_v, top_c = max(ne, key=lambda kv: kv[1])
            single = max(len(v) for v, _ in ne) == 1
            if single and top_c < floor:
                continue
            key = ("ins", pos)
            idxs = [
                i
                for i, rw in enumerate(ctx.feats)
                if (rw.get(key, "") == top_v if single else rw.get(key, ""))
            ]
            if _pmatch(ctx, pos, idxs):
                continue
            d = _delta(ctx, pos, idxs)
            if d > 0 and d % 3 != 0 and not _near_benign(ctx, pos):
                ui = unit_idx(ctx.bounds, pos)
                at_tail = pos <= ctx.bounds[ui] + 1 or pos >= ctx.bounds[ui + 1] - 2
                stut = at_tail and top_v.strip("C") == "" and d <= 3 and tail_bg > 0.0
                if not (stut and _binom_upper_tail(len(idxs), tot, tail_bg) > bonf_t):
                    return True
        elif k == "col" and pos in del_cols:
            idxs = [i for i, rw in enumerate(ctx.feats) if rw.get(("col", pos)) == "-"]
            d = _delta(ctx, pos, idxs, exclude_tail=True)
            adj = d <= -4 or (pos - 1) in del_cols or (pos + 1) in del_cols
            ok_d = d <= -2 and d % 3 != 0 and adj
            if ok_d and not _near_benign(ctx, pos) and not _pmatch(ctx, pos, idxs):
                return True
    bf = minor_read_floor(len(ctx.clean), s_set)
    sh_a = max(SLIPPAGE_BINOM_ALPHA / max(1, len(ctx.meta)), SLIPPAGE_SMALL_SHIFTED_BINOM_MAX)
    sh_b = sh_a if len(ctx.clean) < SLIPPAGE_SMALL_SHADOW_MAX else None
    sq, pr, mt, cl, im = ctx.seqs, ctx.projs, ctx.meta, ctx.clean, ctx.impure
    imp = _impure_run_excess(
        len(ctx.cons),
        sq,
        pr,
        mt,
        cl,
        im,
        s_set,
        cons=ctx.cons,
        positive_only=True,
        binom_cutoff=sh_b,
    )
    for s, idxs in imp:
        ok_i = len(idxs) >= bf and not _near_benign(ctx, s[1]) and not _pmatch(ctx, s[1], idxs)
        if ok_i and (d := _delta(ctx, s[1], idxs)) > 0 and d % 3 != 0:
            return True
    if mt:
        rm_raw = run_minor_sites(cl, ctx.strands, mt, s_set, ctx.known, impure=None)
        for rm in unparented_run_minor_sites(rm_raw, mt, cl, ctx.exp, clean_tag=CLEAN):
            s, dm = rm["site"], rm["minor"] - rm["major"]
            if (
                rm["observation"] == CLEAN
                and dm > 0
                and dm % 3 != 0
                and not _near_benign(ctx, s[1])
            ):
                idxs = [i for i, rw in enumerate(cl) if rw.get(s) == rm["minor"]]
                if (d := _delta(ctx, s[1], idxs)) > 0 and d % 3 != 0:
                    return True
    wf, win = min(bf, s_set.phase_min_minor_reads), s_set.phase_run_bg_window
    cl_ex = _clean_run_excess(
        mt, cl, s_set, binom_cutoff=sh_b, expected_lens=ctx.exp, strands=ctx.strands
    )
    for s, rl, ol, rate, bg in cl_ex:
        # Intentional: -1 bp homopolymer shortening is +2 mod 3 (non-MUC1-fs) and dominates
        # ONT/shifted-WT stutter; multi-base frameshift deletions (e.g. delGCCCA/del18_31)
        # are caught by the del_cols column-deletion loop above.
        if ol <= rl or (ol - rl) % 3 == 0 or _near_benign(ctx, s[1]):
            continue
        is_w = ol - rl > win
        idxs = [
            i
            for i, rw in enumerate(cl)
            if (o := rw.get(s)) is not None and (o - rl > win if is_w else o == ol)
        ]
        if len(idxs) < (wf if is_w else bf):
            continue
        if len(cl) >= 30 and not is_w:
            a_rm, sh_m = s_set.phase_run_minor_alpha, s_set.phase_run_minor_min_share
            bnd = length_aware_share_bound(cl, ctx.strands, mt, s, (rl, ol), a_rm, s_set)
            if (bnd is None or bnd < sh_m) and rate < SLIPPAGE_RUN_MINOR_STRONG_RATIO * max(
                bg, 0.02
            ):
                continue
        if (d := _delta(ctx, s[1], idxs)) > 0 and d % 3 != 0:
            return True
    wins = ctx.pm.inherited_long_windows if ctx.pm is not None else ()
    return bool(wins) and inherited_long_window_excess(
        wins, None, mt, cl, ctx.exp, s_set, seqs=sq, projs=pr, bounds=ctx.bounds
    )


def _scan_normal_col_ins(ctx: _BandCtx) -> tuple[int, int, bool]:
    col_hits = unp = 0
    ins_hit = False
    gap_af = ctx.settings.phase_gap_af_factor * ctx.settings.het_af_min
    gc, ins_by_v = set(), Counter[str]()
    ins_tot = n_ins = 0
    for (k, pos), c in ctx.counts.items():
        if k == "col":
            t = sum(c.values())
            if t > 0 and c.get("-", 0) >= minor_read_floor(t, ctx.settings):
                gc.add(pos)
        elif k == "ins":
            n_ins, ins_tot = n_ins + 1, ins_tot + sum(c.values())
            ins_by_v.update({v: n for v, n in c.items() if v})
    p1_gaps: dict[int, set[int]] = {}
    ins_a = _BINOM_ALPHA / max(1, n_ins)
    for (k, pos), c in ctx.counts.items():
        if not (tot := sum(c.values())):
            continue
        req = minor_read_floor(tot, ctx.settings)
        p1r = max(_MIN_RUN_SITES_READS, math.ceil(_P1_RARE_AF_MIN * tot))
        if k == "ins":
            if ins_hit or (ne := tot - c.get("", 0)) < p1r or _near_benign(ctx, pos):
                continue
            if not _pmatch(ctx, pos, [i for i, rw in enumerate(ctx.feats) if rw.get(("ins", pos))]):
                items = [(v, n) for v, n in c.items() if v]
                if ne >= req and (
                    max(len(v) for v, _ in items) > 1 or max(n for _, n in items) >= req
                ):
                    ins_hit = True
                else:
                    for v, n in items:
                        bg_i = (ins_by_v[v] - n + 0.5) / max(1.0, ins_tot - tot + 1.0)
                        if (
                            n >= p1r
                            and len(v) % 3 != 0
                            and binom_rate_exceeds(
                                n, tot, bg_i, _RUN_MINOR_MIN_RATIO, _P1_RARE_AF_MIN, ins_a
                            )
                        ):
                            ins_hit = True
                            break
        elif k == "col":
            ref_b = ctx.cons[pos]
            alt_sum = sum(v for b, v in c.items() if b != ref_b)
            if c.get("-", 0) >= p1r and alt_sum >= p1r and not _near_benign(ctx, pos):
                g_idxs = [i for i, rw in enumerate(ctx.feats) if rw.get(("col", pos)) == "-"]
                if not _pmatch(ctx, pos, g_idxs):
                    p1_gaps[pos] = set(g_idxs)
            for base, cnt in c.most_common():
                if base == ref_b:
                    continue
                if base == "-" and (pos - 1) not in gc and (pos + 1) not in gc:
                    if cnt >= req and cnt / tot >= gap_af:
                        col_hits, unp = col_hits + 1, unp + 1
                elif (cnt >= 2 and cnt / tot >= ctx.settings.qc_residual_af) or cnt >= req:
                    col_hits += 1
                    c_idxs = [i for i, rw in enumerate(ctx.feats) if rw.get(("col", pos)) == base]
                    if base == "-" or not _pmatch(ctx, pos, c_idxs):
                        unp += 1
                break
    if not ins_hit and len(p1_gaps) >= 2:
        sg = sorted(p1_gaps)
        for idx_g, p1 in enumerate(sg):
            req_s = max(
                _MIN_RUN_SITES_READS,
                math.ceil(_P1_RARE_AF_MIN * sum(ctx.counts[("col", p1)].values())),
            )
            for p2 in sg[idx_g + 1 :]:
                ok_g = p2 - p1 <= 5 and len(sh := sorted(p1_gaps[p1] & p1_gaps[p2])) >= req_s
                if ok_g and abs(d := _delta(ctx, p1, sh)) >= 2 and d % 3 != 0:
                    return col_hits, unp, True
    return col_hits, unp, ins_hit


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
    threads: int = 1,
) -> ShadowHet:
    """Assess single-pass heterogeneity over ``reads`` aligned against ``cons``."""
    if not reads or not cons:
        return ShadowHet(0, True)
    ordered = sorted(reads, key=lambda sp: (sp.name, sp.seq))
    cap = min(settings.phase_max_site_reads, len(ordered))
    rng = random.Random(settings.seed + seed_offset)
    sampled = ordered if len(ordered) <= cap else rng.sample(ordered, cap)
    seqs, strands = [sp.seq for sp in sampled], [sp.strand for sp in sampled]
    clean: list[dict[Site, int]] = []
    impure: list[dict[Site, int]] = []
    projs: list[Columns] = []
    counts: dict[Site, Counter[Any]] = {}
    feats, meta = features(
        cons,
        seqs,
        settings,
        clean=clean,
        impure=impure,
        projections=projs,
        counts_out=counts,
        threads=threads,
    )
    known_ev = known if known is not None else KnownEventSites()
    bounds = unit_bounds(cons, repeat_seqs, unit_bp)
    pm, min_r = parent_model, settings.phase_run_min_len
    exp = expected_run_lens_map(cons, bounds, meta, pm.allowed_units, min_r) if pm and meta else {}
    a_s = settings.phase_run_minor_alpha
    sh_a = a_s / max(1, len(meta)) if len(sampled) < 30 else max(a_s, SLIPPAGE_RUN_MINOR_ALPHA)
    sh_s = settings if sh_a == a_s else replace(settings, phase_run_minor_alpha=sh_a)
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
        sh_s,
        unit_bp,
        known_ev,
        bounds,
        benign_repeats or set(),
        pm,
        exp,
    )
    col_hits, unp, ins_hit = _scan_normal_col_ins(ctx)
    if allow_col_snps and col_hits > 2:
        sh_f = len(sampled) >= SLIPPAGE_MIN_VERIFY_READS and _shifted_band_frameshift_hit(ctx)
        return ShadowHet(col_hits, sh_f)
    if (not allow_col_snps and unp > 0) or ins_hit:
        return ShadowHet(col_hits, True)
    if not meta:
        return ShadowHet(col_hits, False)
    if len(sampled) >= settings.phase_min_minor_reads:
        rm_raw = run_minor_sites(clean, strands, meta, sh_s, known_ev, impure=impure)
        for rm in unparented_run_minor_sites(rm_raw, meta, clean, exp, clean_tag=CLEAN):
            idxs = [i for i, r in enumerate(impure) if rm["site"] in r]
            if rm["observation"] == CLEAN or not _pmatch(ctx, rm["site"][1], idxs):
                return ShadowHet(col_hits, True)
    md = check_modal_drift
    cl_args = (meta, clean, settings)
    if _clean_run_excess(
        *cl_args, wide_only_above=30, expected_lens=exp, strands=strands, check_modal_drift=md
    ):
        return ShadowHet(col_hits, True)
    imp_hits = _impure_run_excess(len(cons), seqs, projs, meta, clean, impure, settings, cons=cons)
    if any(not _pmatch(ctx, s[1], idxs) for s, idxs in imp_hits):
        return ShadowHet(col_hits, True)
    wins = pm.inherited_long_windows if pm is not None else ()
    w_hit = bool(wins) and inherited_long_window_excess(
        wins, None, meta, clean, exp, settings, seqs=seqs, projs=projs, bounds=bounds
    )
    return ShadowHet(col_hits, w_hit)
