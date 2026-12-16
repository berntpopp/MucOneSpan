"""Parent-relative template modeling, unit-shift combinatorics, and inherited-run expectations."""

from __future__ import annotations

import math
import statistics
from bisect import bisect_right
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from muc_one_span.classify import classify_sequence
from muc_one_span.config import RepeatDictionary
from muc_one_span.hybrid.align import Columns
from muc_one_span.hybrid.polish import _runs
from muc_one_span.hybrid.stats import (
    _BINOM_ALPHA,
    _MIN_RUN_SITES_READS,
    _RUN_MINOR_MIN_RATIO,
    Site,
    binom_rate_exceeds,
)
from muc_one_span.muc1_fs import segment_vntr_unit_bounds
from muc_one_span.repeat_alignment import edit_distance
from muc_one_span.settings import HybridSettings

SLIPPAGE_TERMINAL_UNITS = 2
SLIPPAGE_MAX_TERMINAL_EDITS = 2
SLIPPAGE_MAX_EXCESS_EDIT_FRAC = 0.001
SLIPPAGE_MAX_EXCESS_EDIT_FLOOR = 2
SLIPPAGE_POLYCLONAL_EDIT_FRAC = 0.005
SLIPPAGE_POLYCLONAL_LEN_TOL_BP = 6
_INHERITED_LONG_MIN_LEN = 8
_PARENT_UNIT_MAX_EDITS = 3
_PARENT_UNIT_SAMPLE_CAP = 30
_P1_AF_MIN = 0.10


@dataclass(frozen=True)
class ParentSlippageModel:
    """Parent-derived allowed unit sequences and inherited long-HP shift windows."""

    allowed_units: dict[int, frozenset[str]]
    inherited_long_windows: tuple[tuple[int, int, int, int], ...]


def unit_idx(bounds: list[int], pos: int) -> int:
    """Return the 0-based repeat-unit index containing consensus offset ``pos``."""
    return max(0, min(len(bounds) - 2, bisect_right(bounds, pos) - 1))


def _run_span_bounds(
    proj: Columns,
    st: int,
    en: int,
    left_run_base: str | None = None,
    right_run_base: str | None = None,
) -> tuple[int, int]:
    """Read slice ``(left, right)`` spanning consensus run ``[st, en)``, trimming stutter."""
    left = proj.t2q[st - 1] + 1 if st > 0 else proj.t2q[st]
    if left_run_base and st > 0 and (ins_s := proj.ins.get(st, "")):
        left += len(ins_s) - len(ins_s.lstrip(left_run_base))
    right = proj.t2q[en]
    if right_run_base and (ins_e := proj.ins.get(en, "")):
        right -= len(ins_e) - len(ins_e.rstrip(right_run_base))
    return left, max(left, right)


def unit_bounds(seq: str, repeat_seqs: set[str] | None, unit_bp: int) -> list[int]:
    """Segment ``seq`` into repeat-unit boundaries, splitting and aligning merged variants."""
    raw = (
        segment_vntr_unit_bounds(seq, repeat_seqs, unit_len=unit_bp)
        if repeat_seqs
        else list(range(0, len(seq) + 1, unit_bp))
    )
    if not raw or raw[-1] != len(seq):
        raw.append(len(seq))
    out, thresh = [raw[0]], round(1.7 * unit_bp)
    for nxt in raw[1:]:
        while nxt - (cur := out[-1]) >= thresh:
            c_in = seq[cur : cur + unit_bp]
            n_in = seq[nxt - unit_bp : nxt]
            use_r = repeat_seqs and c_in not in repeat_seqs and n_in in repeat_seqs
            cut = nxt - unit_bp if use_r else cur + unit_bp
            if cut <= cur or cut >= nxt:
                break
            out.append(cut)
        out.append(nxt)
    if repeat_seqs:
        for i in range(1, len(out) - 1):
            a, b, c = out[i - 1], out[i], out[i + 1]
            if b - a == unit_bp and c - b != unit_bp and seq[a:b] not in repeat_seqs:
                cand = seq[c - unit_bp : c]
                if cand in repeat_seqs or min(edit_distance(cand, r) for r in repeat_seqs) <= 2:
                    out[i] = c - unit_bp
    return out


def segment_units(seq: str, repeat_seqs: set[str] | None, unit_bp: int) -> list[str]:
    """Return repeat-unit slices of ``seq``."""
    b = unit_bounds(seq, repeat_seqs, unit_bp)
    return [seq[b[i] : b[i + 1]] for i in range(len(b) - 1)]


def flex_unit_indices(units: Sequence[str], term_units: int, unit_bp: int) -> list[int]:
    """Return interior unit indices eligible for whole-unit PCR slippage."""
    hi = len(units) - term_units
    return [i for i in range(term_units, hi) if abs(len(units[i]) - unit_bp) <= 2]


def add_allowed_unit_shifts(
    allowed: dict[int, set[str]], u: Sequence[str], flex: Sequence[int], delta: int, target_u: int
) -> bool:
    """Populate per-slot allowed parent unit sequences for ``delta`` in {-1, -2, +1}."""
    if delta == -1 and flex:
        lo, hi = flex[0], flex[-1]
        for r in range(target_u):
            if hi > r:
                allowed[r].add(u[r])
            if lo <= r:
                allowed[r].add(u[r + 1])
        return True
    if delta == 1 and flex:
        lo, hi = flex[0], flex[-1]
        for r in range(target_u):
            if r < len(u) and hi >= r:
                allowed[r].add(u[r])
            if r >= 1 and lo < r:
                allowed[r].add(u[r - 1])
        return True
    if delta == -2 and len(flex) >= 2:
        f0, f1, fn2, fn1 = flex[0], flex[1], flex[-2], flex[-1]
        for r in range(target_u):
            if fn2 > r:
                allowed[r].add(u[r])
            if f0 <= r < fn1 - 1:
                allowed[r].add(u[r + 1])
            if f1 <= r + 1:
                allowed[r].add(u[r + 2])
        return True
    return False


def merge_shift_windows(
    compat_longs: Sequence[Sequence[int]], raw_wins: Sequence[tuple[int, int]], delta: int
) -> tuple[tuple[int, int, int, int], ...]:
    """Merge overlapping inherited-long windows and compute (lo, hi, min_c, max_c) specs."""
    merged: list[list[int]] = []
    for lo_w, hi_w in sorted(raw_wins):
        if merged and lo_w <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], hi_w)
        else:
            merged.append([lo_w, hi_w])
    specs = []
    for lo_w, hi_w in merged:
        lo_s, hi_s = max(0, lo_w - max(0, delta)), hi_w - min(0, delta)
        cnts = [sum(lo_s <= k <= hi_s for k in lk) for lk in compat_longs]
        specs.append((lo_w, hi_w, min(cnts), max(cnts)))
    return tuple(specs)


def best_parent_unit_template(
    s_units: Sequence[str], u_units: Sequence[str], delta: int, flex: Sequence[int]
) -> list[str] | None:
    """Return the slippage unit sequence of ``u_units`` maximizing unit matches to ``s_units``."""
    k_len = len(s_units)
    if delta == -1 and flex:
        i = max(
            flex, key=lambda idx: sum(s_units[r] == u_units[r + (r >= idx)] for r in range(k_len))
        )
        return [*u_units[:i], *u_units[i + 1 :]]
    if delta == 1 and flex:
        i = max(
            flex, key=lambda idx: sum(s_units[r] == u_units[r - (r > idx)] for r in range(k_len))
        )
        return [*u_units[: i + 1], u_units[i], *u_units[i + 1 :]]
    if delta == -2 and len(flex) >= 2:
        pref, mid, suff = [0] * (k_len + 1), [0] * (k_len + 1), [0] * (k_len + 1)
        for r in range(k_len):
            pref[r + 1] = pref[r] + int(s_units[r] == u_units[r])
            mid[r + 1] = mid[r] + int(s_units[r] == u_units[r + 1])
            q = k_len - 1 - r
            suff[q] = suff[q + 1] + int(s_units[q] == u_units[q + 2])
        cands = (
            (pref[i] + mid[j - 1] - mid[i] + suff[j - 1], i, j)
            for a, i in enumerate(flex)
            for j in flex[a + 1 :]
        )
        _, bi, bj = max(cands)
        return [u for idx, u in enumerate(u_units) if idx not in (bi, bj)]
    return None


def build_parent_slippage_model(
    target_u: int, parents: Sequence[str], delta: int, unit_bp: int, repeat_seqs: set[str] | None
) -> ParentSlippageModel | None:
    """Build per-slot allowed parent units and inherited long-HP shift windows."""
    allowed: dict[int, set[str]] = {r: set() for r in range(target_u)}
    compat_longs: list[list[int]] = []
    raw_wins: list[tuple[int, int]] = []
    for p_seq in parents:
        u = segment_units(p_seq, repeat_seqs, unit_bp)
        flex = flex_unit_indices(u, SLIPPAGE_TERMINAL_UNITS, unit_bp)
        if len(u) + delta != target_u or not add_allowed_unit_shifts(
            allowed, u, flex, delta, target_u
        ):
            continue
        long_k = [
            k
            for k, un in enumerate(u)
            if any(b == "C" for _, _, b in _runs(un, _INHERITED_LONG_MIN_LEN))
        ]
        compat_longs.append(long_k)
        for k in long_k:
            lo, hi = max(0, k + min(0, delta)), min(target_u - 1, k + max(0, delta))
            if lo <= hi:
                raw_wins.append((lo, hi))
    if not compat_longs:
        return None
    f_map = {r: frozenset(v) for r, v in allowed.items()}
    return ParentSlippageModel(f_map, merge_shift_windows(compat_longs, raw_wins, delta))


def match_polyclonal_template(
    sh_cons: str,
    parents: Sequence[str],
    delta: int,
    unit_bp: int,
    repeat_dict: RepeatDictionary | None,
    repeat_seqs: set[str] | None,
    pm: ParentSlippageModel | None,
    match_parent_fn: Callable[[str, Sequence[str]], tuple[bool, int | None]],
) -> tuple[bool, str | None, int | None]:
    """Match a polyclonal chimeric consensus to an exact parent slippage template when safe."""
    if pm is None:
        return False, None, None
    if repeat_dict is not None:
        sh_fs = (classify_sequence(sh_cons, repeat_dict).get("muc1_fs") or {}).get(
            "produces_muc1_fs"
        ) is True
        par_fs = any(
            (classify_sequence(pc, repeat_dict).get("muc1_fs") or {}).get("produces_muc1_fs")
            is True
            for pc in parents
        )
        if sh_fs and not par_fs:
            return False, None, None
    s_units, best = segment_units(sh_cons, repeat_seqs, unit_bp), None
    for p_seq in parents:
        if abs(len(sh_cons) - (len(p_seq) + delta * unit_bp)) > SLIPPAGE_POLYCLONAL_LEN_TOL_BP:
            continue
        u_units = segment_units(p_seq, repeat_seqs, unit_bp)
        flex = flex_unit_indices(u_units, SLIPPAGE_TERMINAL_UNITS, unit_bp)
        if len(u_units) + delta != len(s_units):
            continue
        if (t_units := best_parent_unit_template(s_units, u_units, delta, flex)) is None:
            continue
        wins = pm.inherited_long_windows
        bad_s = any(
            len(pm.allowed_units.get(r, ())) <= 1
            and not any(lo <= r <= hi for lo, hi, _, _ in wins)
            for r, su in enumerate(s_units)
            if su != t_units[r]
        )
        if bad_s:
            continue
        t_cand = "".join(t_units)
        ed = edit_distance(sh_cons, t_cand)
        if ed <= max(
            SLIPPAGE_MAX_EXCESS_EDIT_FLOOR, round(SLIPPAGE_POLYCLONAL_EDIT_FRAC * len(t_cand))
        ):
            ok, ex = match_parent_fn(t_cand, [p_seq])
            if ok and ex is not None and (best is None or (ed, ex) < (best[0], best[1])):
                best = (ed, ex, t_cand)
    return (True, best[2], best[1]) if best is not None else (False, None, None)


def expected_run_lens_map(
    cons: str,
    bounds: list[int],
    meta: Mapping[Site, tuple[str, int]],
    allowed_units: Mapping[int, frozenset[str]],
    min_run_len: int,
) -> dict[Site, frozenset[int]]:
    """Expected run lengths per site across parent units, allowing benign C>=10 +-1/7 stutter."""
    out: dict[Site, frozenset[int]] = {}
    for site, (base, rl) in meta.items():
        r_idx = unit_idx(bounds, site[1])
        loc, lens = site[1] - bounds[r_idx], {rl}
        for u in allowed_units.get(r_idx, ()):
            for st, en, b in _runs(u, min_run_len):
                adj = (
                    abs(st - loc) <= 4 and st > 0 and site[1] > 0 and u[st - 1] == cons[site[1] - 1]
                )
                if b == base and (st == loc or adj):
                    rlen = en - st
                    lens.update(
                        (rlen, rlen - 1, rlen + 1, 7) if b == "C" and rlen >= 10 else (rlen,)
                    )
        out[site] = frozenset(lens)
    return out


def parent_explained_run_obs(
    obs_len: int, exp_lens: frozenset[int], base: str, ref_len: int, *, wide_c_tol: bool
) -> bool:
    """True when a clean run observation matches parent-derived lengths (never benign C8)."""
    if obs_len in exp_lens:
        return True
    if not (wide_c_tol and base == "C" and obs_len > ref_len and (obs_len - ref_len) % 3 == 0):
        return False
    return any(ln >= 10 and abs(obs_len - ln) <= 2 for ln in exp_lens)


def unparented_run_minor_sites(
    rm_raw: Sequence[dict[str, Any]],
    meta: Mapping[Site, tuple[str, int]],
    clean: Sequence[Mapping[Site, int]],
    expected_lens: Mapping[Site, frozenset[int]],
    *,
    clean_tag: str,
) -> list[dict[str, Any]]:
    """Return ``run_minor_sites`` hits not explained by inherited parent run lengths."""
    if not expected_lens:
        return list(rm_raw)
    out = []
    for rm in rm_raw:
        site, (base, rl) = rm["site"], meta[rm["site"]]
        if rm["observation"] == clean_tag and (exp := expected_lens.get(site)):
            bad = {
                row[site]
                for row in clean
                if site in row
                and row[site] != rl
                and not parent_explained_run_obs(row[site], exp, base, rl, wide_c_tol=True)
            }
            if rm["minor"] not in bad:
                continue
        out.append(rm)
    return out


def inherited_long_window_excess(
    windows: tuple[tuple[int, int, int, int], ...],
    site_units: Mapping[Site, int] | None,
    meta: Mapping[Site, tuple[str, int]],
    clean: Sequence[Mapping[Site, int]],
    expected_lens: Mapping[Site, frozenset[int]],
    settings: HybridSettings,
    *,
    extra_long_reads: Mapping[int, set[int]] | None = None,
    seqs: Sequence[str] | None = None,
    projs: Sequence[Columns] | None = None,
    bounds: list[int] | None = None,
    long_min_len: int = 8,
    missing_frac: float = 0.80,
) -> bool:
    """Catch de novo C8/long excess (or absent inherited C8) inside parent-shift windows."""
    if not windows or not clean:
        return False
    su = site_units if site_units is not None else {s: unit_idx(bounds or [], s[1]) for s in meta}
    extra = dict(extra_long_reads or {})
    if seqs and projs and bounds:
        for lo_w, hi_w, _, _ in windows:
            for u in range(lo_w, min(hi_w + 1, len(bounds) - 1)):
                if u not in extra:
                    lo, hi = bounds[u], bounds[u + 1]
                    extra[u] = {
                        i
                        for i, p in enumerate(projs)
                        if p.covers(lo, hi)
                        and any(
                            b == "C"
                            for _, _, b in _runs(seqs[i][p.t2q[lo] : p.t2q[hi]], long_min_len)
                        )
                    }
    bonf_w = _BINOM_ALPHA / len(windows)
    for win_lo, win_hi, min_long, max_long in windows:
        w_sites: dict[int, Site] = {}
        out_ge8 = out_tot = 0
        for site, (base, rl) in meta.items():
            if base == "C" and rl >= 6:
                exp, r_idx = expected_lens.get(site, frozenset()), su[site]
                if win_lo <= r_idx <= win_hi and any(ln >= long_min_len for ln in exp):
                    w_sites[r_idx] = site
                elif all(ln < long_min_len for ln in exp):
                    for row in clean:
                        if (obs := row.get(site)) is not None:
                            out_tot, out_ge8 = out_tot + 1, out_ge8 + int(obs >= long_min_len)
        extra_u = [u for u in extra if win_lo <= u <= win_hi and u not in w_sites]
        if not (w_sites or extra_u):
            continue
        cnts = [
            sum(1 for s in w_sites.values() if row[s] >= long_min_len)
            + sum(1 for u in extra_u if i in extra[u])
            for i, row in enumerate(clean)
            if all(s in row for s in w_sites.values())
        ]
        if (n_cov := len(cnts)) < _MIN_RUN_SITES_READS:
            continue
        if min_long > 0 and sum(c < min_long for c in cnts) / n_cov >= missing_frac:
            return True
        k_ex = sum(c > max_long for c in cnts)
        p_min = _MIN_RUN_SITES_READS if n_cov < 30 else settings.phase_min_minor_reads
        floor = max(p_min, math.ceil(_P1_AF_MIN * n_cov))
        p_out = (out_ge8 + 0.5) / (out_tot + 1.0) if out_tot > 0 else 0.0
        bg_ex = min(1.0, max(1, len(w_sites) + len(extra_u) - max_long) * p_out)
        if k_ex >= floor and binom_rate_exceeds(
            k_ex, n_cov, bg_ex, _RUN_MINOR_MIN_RATIO, _P1_AF_MIN, bonf_w
        ):
            return True
    return False


def parent_unit_match(
    cons: str,
    seqs: Sequence[str],
    projs: Sequence[Columns],
    strands: Sequence[str],
    bounds: list[int],
    parent_model: ParentSlippageModel | None,
    pos: int,
    carrier_idxs: Sequence[int],
) -> bool:
    """True when carrier reads' whole unit at ``pos`` matches an alternate parent unit."""
    if parent_model is None or not (
        allowed := parent_model.allowed_units.get(r_idx := unit_idx(bounds, pos))
    ):
        return False
    u_lo, u_hi = bounds[r_idx], bounds[r_idx + 1]
    cons_unit = cons[u_lo:u_hi]
    if not (alts := [u for u in allowed if u != cons_unit]):
        return False
    d_cand, d_cons, r_lens, r_units = [], [], [], []
    by_st: dict[str, list[int]] = {"+": [], "-": []}
    for i in carrier_idxs:
        if projs[i].covers(u_lo, u_hi):
            ru = seqs[i][projs[i].t2q[u_lo] : projs[i].t2q[u_hi]]
            r_units.append(ru)
            r_lens.append(len(ru))
            if (st := strands[i]) in by_st:
                by_st[st].append(len(ru))
            d_cand.append(min(edit_distance(ru, c) for c in alts))
            d_cons.append(edit_distance(ru, cons_unit))
            if len(d_cand) >= _PARENT_UNIT_SAMPLE_CAP:
                break
    if not d_cand:
        return False
    best_c = min(alts, key=lambda c: statistics.fmean(edit_distance(ru, c) for ru in r_units))
    c_len = len(best_c)
    if len(by_st["+"]) >= 2 and len(by_st["-"]) >= 2:
        mp, mm = statistics.median(by_st["+"]), statistics.median(by_st["-"])
        len_ok = min(mp, mm) <= c_len + 0.5 and max(mp, mm) >= c_len - 1.5
    else:
        len_ok = c_len - 1.5 <= statistics.median(r_lens) <= c_len + 0.5
    c8_r = sum(any(b == "C" for _, _, b in _runs(ru, 8)) for ru in r_units)
    c8_miss = not any(b == "C" for _, _, b in _runs(best_c, 8)) and c8_r * 4 >= len(r_units)
    return (
        len_ok
        and not c8_miss
        and statistics.median(d_cand) <= _PARENT_UNIT_MAX_EDITS
        and statistics.fmean(d_cand) < statistics.fmean(d_cons)
    )
