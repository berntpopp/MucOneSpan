"""Pure-stdlib statistical and unit-shift primitives for hybrid QC."""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

from muc_one_span.settings import HybridSettings

Site = tuple[str, int]
_ISOLATED_LONG_RUN_MIN_LEN = 8
_MIN_RUN_SITES_READS = 3
_SMALL_SHADOW_MAX = 20
_BINOM_ALPHA = 0.01
_RUN_MINOR_MIN_RATIO = 2.5
_P1_AF_MIN = 0.10
_P1_MIN_SHARE = 0.04


def _binom_term(log_n: float, log_p: float, log_q: float, n: int, i: int) -> float:
    return math.exp(
        log_n - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * log_p + (n - i) * log_q
    )


def binom_upper_tail(k: int, n: int, p: float) -> float:
    """Exact one-sided P(Binomial(n, p) >= k), overflow-safe for any ``n``."""
    if k > n:
        return 0.0
    if k <= 0 or p >= 1.0:
        return 1.0
    if p <= 0.0:
        return 0.0
    log_n, log_p, log_q = math.lgamma(n + 1), math.log(p), math.log1p(-p)
    if k < n * p and k <= n - k + 1:
        return max(
            0.0, min(1.0, 1.0 - sum(_binom_term(log_n, log_p, log_q, n, i) for i in range(k)))
        )
    return min(1.0, sum(_binom_term(log_n, log_p, log_q, n, i) for i in range(k, n + 1)))


def _clopper_pearson_lower(k: int, n: int, tail_prob: float) -> float:
    """Invert P(Binomial(n, p) >= k) == tail_prob via bisection on [0, 1]."""
    if k <= 0:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if mid <= lo or mid >= hi:
            break
        if binom_upper_tail(k, n, mid) < tail_prob:
            lo = mid
        else:
            hi = mid
    return lo


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact two-sided (1 - alpha) Clopper-Pearson confidence interval via binomial tail inversion."""
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must lie in (0, 1), got {alpha!r}")
    if n < 0 or k < 0 or k > n:
        raise ValueError(f"requires 0 <= k <= n and n >= 0, got k={k!r}, n={n!r}")
    if n == 0:
        return (0.0, 1.0)
    half_alpha = 0.5 * alpha
    lower = 0.0 if k == 0 else _clopper_pearson_lower(k, n, half_alpha)
    upper = 1.0 if k == n else 1.0 - _clopper_pearson_lower(n - k, n, half_alpha)
    return (lower, upper)


def pooled_loo_bg(
    base: str,
    ref_len: int,
    obs_key: Any,
    cnt: int,
    tot: int,
    cls_runs: Counter[tuple[str, int]],
    cls_tot: Counter[tuple[str, int]],
    cls_obs: Counter[tuple[str, int, Any]],
    base_tot: Counter[str],
    base_obs: Counter[tuple[str, Any]],
) -> float:
    """Smoothed pooled leave-one-out peer rate with nearest-length same-base fallback."""
    if cls_runs[(base, ref_len)] >= 2:
        p_cnt, p_tot = cls_obs[(base, ref_len, obs_key)] - cnt, cls_tot[(base, ref_len)] - tot
    elif peer_lens := [ln for (b, ln), n_runs in cls_runs.items() if b == base and n_runs >= 2]:
        near_len = min(peer_lens, key=lambda ln: (abs(ln - ref_len), -ln))
        p_cnt, p_tot = cls_obs[(base, near_len, obs_key)], cls_tot[(base, near_len)]
    else:
        p_cnt, p_tot = base_obs[(base, obs_key)] - cnt, base_tot[base] - tot
    return (p_cnt + 0.5) / (p_tot + 1.0) if p_tot > 0 else 0.0


@dataclass
class PooledLooRates:
    """Pooled leave-one-out peer counters across ``(base, ref_len)`` run classes."""

    cls_runs: Counter[tuple[str, int]] = field(default_factory=Counter)
    cls_tot: Counter[tuple[str, int]] = field(default_factory=Counter)
    cls_obs: Counter[tuple[str, int, Any]] = field(default_factory=Counter)
    base_tot: Counter[str] = field(default_factory=Counter)
    base_obs: Counter[tuple[str, Any]] = field(default_factory=Counter)

    def add_class(self, base: str, ref_len: int, tot: int) -> None:
        self.cls_runs[(base, ref_len)] += 1
        self.cls_tot[(base, ref_len)] += tot
        self.base_tot[base] += tot

    def add_obs(self, base: str, ref_len: int, obs_key: Any, cnt: int) -> None:
        self.cls_obs[(base, ref_len, obs_key)] += cnt
        self.base_obs[(base, obs_key)] += cnt

    def bg(self, base: str, ref_len: int, obs_key: Any, cnt: int, tot: int) -> float:
        return pooled_loo_bg(
            base,
            ref_len,
            obs_key,
            cnt,
            tot,
            self.cls_runs,
            self.cls_tot,
            self.cls_obs,
            self.base_tot,
            self.base_obs,
        )


def binom_rate_exceeds(
    cnt: int, tot: int, bg: float, ratio: float, af_min: float, alpha: float
) -> bool:
    """True when ``cnt / tot`` clears ``max(ratio * bg, af_min)`` and binomial p <= ``alpha``."""
    return (
        tot > 0 and cnt / tot >= max(ratio * bg, af_min) and binom_upper_tail(cnt, tot, bg) <= alpha
    )


def minor_read_floor(tot: int, settings: HybridSettings) -> int:
    """Minimum minor-read count at depth ``tot`` (3 below 20 reads, ``phase_min_minor_reads`` above)."""
    base = _MIN_RUN_SITES_READS if tot < _SMALL_SHADOW_MAX else settings.phase_min_minor_reads
    return max(base, math.ceil(settings.het_af_min * tot))


def parent_explained_run_obs(
    obs_len: int, ref_len: int, counts_map: Counter[int], exp_lens: frozenset[int]
) -> bool:
    """True when ``obs_len`` is explained by an inherited parent run shift or its stutter."""
    if not exp_lens:
        return False
    if obs_len in exp_lens:
        return True
    cnt = counts_map.get(obs_len, 0)
    if any(
        el >= 10 and abs(obs_len - el) <= 1 and counts_map.get(el, 0) >= max(2, cnt // 3)
        for el in exp_lens
    ):
        return True
    if ref_len >= 10 and 7 in exp_lens:
        c7_cnt = counts_map.get(7, 0)
        return (obs_len == 6 and c7_cnt >= max(2, cnt // 3)) or (
            obs_len == 8 and c7_cnt >= 4 * max(1, cnt)
        )
    return False


def clean_run_excess_hits(
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    wide_only_above: int | None = None,
    binom_cutoff: float | None = None,
    expected_lens: dict[Site, frozenset[int]] | None = None,
    share_bound_fn: Callable[[Site, int, int], float | None] | None = None,
    check_modal_drift: bool = False,
) -> list[tuple[Site, int, int, float, float]]:
    """Return ``(site, ref_len, obs_len, rate, bg)`` for clean minors exceeding pooled LOO peers."""
    clean_counts: dict[Site, Counter[int]] = {site: Counter() for site in meta}
    for row in clean:
        for site, obs_len in row.items():
            clean_counts[site][obs_len] += 1
    bg_win, rates = settings.phase_run_bg_window, PooledLooRates()
    for site, (base, ref_len) in meta.items():
        if (c_tot := sum(clean_counts[site].values())) <= 0:
            continue
        rates.add_class(base, ref_len, c_tot)
        exp = expected_lens.get(site, frozenset()) if expected_lens else frozenset()
        for obs_len, cnt in clean_counts[site].items():
            if (delta := obs_len - ref_len) != 0 and not parent_explained_run_obs(
                obs_len, ref_len, clean_counts[site], exp
            ):
                rates.add_obs(
                    base,
                    ref_len,
                    ("wide", 1 if delta > 0 else -1) if abs(delta) > bg_win else delta,
                    cnt,
                )
    af_min = settings.het_af_min
    bonf = _BINOM_ALPHA / max(1, len(meta)) if binom_cutoff is None else binom_cutoff
    wide_only = wide_only_above is not None and len(clean) >= wide_only_above
    hits: list[tuple[Site, int, int, float, float]] = []
    for site, (base, ref_len) in meta.items():
        if (c_tot := sum(clean_counts[site].values())) < _MIN_RUN_SITES_READS:
            continue
        floor, n_cls = minor_read_floor(c_tot, settings), rates.cls_runs[(base, ref_len)]
        exp = expected_lens.get(site, frozenset()) if expected_lens else frozenset()
        modal_obs = clean_counts[site].most_common(1)[0][0]
        wide_by_sign: dict[int, list[tuple[int, int]]] = {1: [], -1: []}
        for obs_len, cnt in clean_counts[site].items():
            if (delta := obs_len - ref_len) == 0 or parent_explained_run_obs(
                obs_len, ref_len, clean_counts[site], exp
            ):
                continue
            if abs(delta) > bg_win:
                wide_by_sign[1 if delta > 0 else -1].append((obs_len, cnt))
                continue
            is_p1 = wide_only and delta > 0 and delta % 3 == 1
            eff_floor = (
                max(settings.phase_min_minor_reads, math.ceil(_P1_AF_MIN * c_tot))
                if is_p1
                else floor
            )
            eff_af = _P1_AF_MIN if is_p1 else af_min
            if (
                wide_only and not is_p1 and not (check_modal_drift and obs_len == modal_obs)
            ) or cnt < eff_floor:
                continue
            if n_cls < 2 and ref_len > _ISOLATED_LONG_RUN_MIN_LEN and delta < 0:
                continue
            bg = rates.bg(base, ref_len, delta, cnt, c_tot)
            if binom_rate_exceeds(cnt, c_tot, bg, _RUN_MINOR_MIN_RATIO, eff_af, bonf):
                if (
                    is_p1
                    and cnt / c_tot < af_min
                    and share_bound_fn is not None
                    and (
                        (bnd := share_bound_fn(site, ref_len, obs_len)) is None
                        or bnd < _P1_MIN_SHARE
                    )
                ):
                    continue
                hits.append((site, ref_len, obs_len, cnt / c_tot, bg))
        for sign, items in wide_by_sign.items():
            if not items or (n_cls < 2 and ref_len > _ISOLATED_LONG_RUN_MIN_LEN and sign < 0):
                continue
            cnt = sum(c for _, c in items)
            bg = rates.bg(base, ref_len, ("wide", sign), cnt, c_tot)
            if cnt >= min(floor, settings.phase_min_minor_reads) and binom_rate_exceeds(
                cnt, c_tot, bg, _RUN_MINOR_MIN_RATIO, 0.0, bonf
            ):
                top_obs = max(items, key=lambda kv: (kv[1], -abs(kv[0] - ref_len)))[0]
                hits.append((site, ref_len, top_obs, cnt / c_tot, bg))
    return hits


def impure_group_excess_hits(
    meta: dict[Site, tuple[str, int]],
    b_totals: dict[Site, int],
    site_groups: dict[Site, dict[tuple[int, str], list[int]]],
    rates: PooledLooRates,
    settings: HybridSettings,
    *,
    positive_only: bool = False,
    binom_cutoff: float | None = None,
) -> list[tuple[Site, list[int]]]:
    """Return ``(site, idxs)`` for signature-grouped impure frameshifts exceeding LOO peers."""
    bonf = _BINOM_ALPHA / max(1, len(meta)) if binom_cutoff is None else binom_cutoff
    hits: list[tuple[Site, list[int]]] = []
    for site, groups in site_groups.items():
        base, ref_len = meta[site]
        b_tot = b_totals[site]
        if b_tot < _MIN_RUN_SITES_READS:
            continue
        floor = minor_read_floor(b_tot, settings)
        for sig, idxs in groups.items():
            if (not positive_only or sig[0] > 0) and len(idxs) >= floor:
                bg = rates.bg(base, ref_len, sig, len(idxs), b_tot)
                if binom_rate_exceeds(
                    len(idxs), b_tot, bg, _RUN_MINOR_MIN_RATIO, settings.het_af_min, bonf
                ):
                    hits.append((site, idxs))
    return hits


def inherited_long_window_excess(
    windows: tuple[tuple[int, int, int, int], ...],
    site_units: dict[Site, int],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    expected_lens: dict[Site, frozenset[int]],
    settings: HybridSettings,
    *,
    extra_long_reads: dict[int, set[int]] | None = None,
    long_min_len: int = 8,
    missing_frac: float = 0.80,
) -> bool:
    """Catch de novo C8/long excess (or absent inherited C8) inside parent-shift windows."""
    if not windows or not clean:
        return False
    bonf_w = _BINOM_ALPHA / len(windows)
    for win_lo, win_hi, min_long, max_long in windows:
        w_sites: dict[int, Site] = {}
        out_ge8 = out_tot = 0
        for site, (base, rl) in meta.items():
            if base != "C" or rl < 6:
                continue
            exp, r_idx = expected_lens.get(site, frozenset()), site_units[site]
            if win_lo <= r_idx <= win_hi and any(ln >= long_min_len for ln in exp):
                w_sites[r_idx] = site
            elif all(ln < long_min_len for ln in exp):
                for row in clean:
                    if (obs := row.get(site)) is not None:
                        out_tot += 1
                        out_ge8 += int(obs >= long_min_len)
        extra_u = [
            u for u in (extra_long_reads or {}) if win_lo <= u <= win_hi and u not in w_sites
        ]
        if not w_sites and not extra_u:
            continue
        counts_ge8 = [
            sum(1 for s in w_sites.values() if row[s] >= long_min_len)
            + sum(1 for u in extra_u if i in (extra_long_reads or {})[u])
            for i, row in enumerate(clean)
            if all(s in row for s in w_sites.values())
        ]
        if (n_cov := len(counts_ge8)) < _MIN_RUN_SITES_READS:
            continue
        if min_long > 0 and sum(c < min_long for c in counts_ge8) / n_cov >= missing_frac:
            return True
        k_excess = sum(c > max_long for c in counts_ge8)
        floor = max(
            _MIN_RUN_SITES_READS if n_cov < 30 else settings.phase_min_minor_reads,
            math.ceil(_P1_AF_MIN * n_cov),
        )
        p_c7_ge8 = (out_ge8 + 0.5) / (out_tot + 1.0) if out_tot > 0 else 0.0
        bg_excess = min(1.0, max(1, len(w_sites) + len(extra_u) - max_long) * p_c7_ge8)
        if k_excess >= floor and binom_rate_exceeds(
            k_excess, n_cov, bg_excess, _RUN_MINOR_MIN_RATIO, _P1_AF_MIN, bonf_w
        ):
            return True
    return False


def tail_p1_background(meta: dict[Site, tuple[str, int]], clean: list[dict[Site, int]]) -> float:
    """Smoothed rate of +1 C homopolymer stutter across C runs >= 6 bp."""
    p1 = tot = 0
    for site, (base, ref_len) in meta.items():
        if base == "C" and ref_len >= 6:
            for row in clean:
                if (obs := row.get(site)) is not None:
                    tot += 1
                    p1 += int(obs == ref_len + 1)
    return (p1 + 0.5) / (tot + 1.0) if tot > 0 else 0.0


def shifted_clean_run_candidates(
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    binom_cutoff: float | None,
    expected_lens: dict[Site, frozenset[int]],
    share_bound_fn: Callable[[Site, int, int], float | None],
    relax_alpha_min_reads: int,
    strong_ratio: float,
) -> list[tuple[Site, list[int]]]:
    """Return ``(site, carrier_idxs)`` for clean +mod3 run lengthenings in a shifted band."""
    band_floor = minor_read_floor(len(clean), settings)
    wide_floor = min(band_floor, settings.phase_min_minor_reads)
    p1_floor = max(settings.phase_min_minor_reads, math.ceil(_P1_AF_MIN * len(clean)))
    out: list[tuple[Site, list[int]]] = []
    for site, ref_len, obs_len, rate, bg in clean_run_excess_hits(
        meta,
        clean,
        settings,
        binom_cutoff=binom_cutoff,
        expected_lens=expected_lens,
        share_bound_fn=share_bound_fn,
    ):
        if obs_len <= ref_len or (obs_len - ref_len) % 3 == 0:
            continue
        is_wide = obs_len - ref_len > settings.phase_run_bg_window
        idxs = [
            i
            for i, r in enumerate(clean)
            if (obs := r.get(site)) is not None
            and (obs - ref_len > settings.phase_run_bg_window if is_wide else obs == obs_len)
        ]
        min_req = (
            wide_floor
            if is_wide
            else (
                p1_floor
                if len(clean) >= relax_alpha_min_reads and (obs_len - ref_len) % 3 == 1
                else band_floor
            )
        )
        if len(idxs) < min_req:
            continue
        if len(clean) >= relax_alpha_min_reads and not is_wide:
            bnd = share_bound_fn(site, ref_len, obs_len)
            if rate < settings.het_af_min:
                if bnd is None or bnd < _P1_MIN_SHARE:
                    continue
            elif (
                bnd is None or bnd < settings.phase_run_minor_min_share
            ) and rate < strong_ratio * max(bg, 0.02):
                continue
        out.append((site, idxs))
    return out


def gap_cols(counts: dict[Site, Counter[Any]], settings: HybridSettings, min_tot: int) -> set[int]:
    """Return column positions whose '-' gap count clears the minor-read floor."""
    return {
        pos
        for (k, pos), c in counts.items()
        if k == "col"
        and (tot := sum(c.values())) >= min_tot
        and c.get("-", 0) >= minor_read_floor(tot, settings)
    }


def effective_shadow_settings(
    settings: HybridSettings, n_reads: int, n_meta: int, *, relax_min_reads: int, relax_alpha: float
) -> HybridSettings:
    """Relax ``phase_run_minor_alpha`` for >=30-read shadows and Bonferroni-correct below."""
    if n_reads < relax_min_reads:
        return replace(
            settings, phase_run_minor_alpha=settings.phase_run_minor_alpha / max(1, n_meta)
        )
    return (
        settings
        if settings.phase_run_minor_alpha >= relax_alpha
        else replace(settings, phase_run_minor_alpha=relax_alpha)
    )


def unparented_run_minor_sites(
    entries: Sequence[dict[str, Any]],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    expected_lens: dict[Site, frozenset[int]],
    *,
    clean_tag: str,
) -> list[dict[str, Any]]:
    """Filter ``run_minor_sites`` output to entries not explained by parent run shifts."""
    out: list[dict[str, Any]] = []
    for rm in entries:
        if rm["observation"] != clean_tag:
            out.append(rm)
            continue
        site = rm["site"]
        cnt_map = Counter(r[site] for r in clean if site in r)
        if not parent_explained_run_obs(
            rm["minor"], meta[site][1], cnt_map, expected_lens.get(site, frozenset())
        ):
            out.append(rm)
    return out


def ins_carrier_info(
    feats: list[dict[Site, Any]], c: Counter[Any], pos: int, floor: int
) -> tuple[str, list[int]] | None:
    """Return ``(top_inserted_str, carrier_read_indices)`` for an insertion slot, or None."""
    non_empty = [(v, n) for v, n in c.items() if v]
    top_val, top_cnt = max(non_empty, key=lambda kv: kv[1])
    single = max(len(v) for v, _ in non_empty) == 1
    if single and top_cnt < floor:
        return None
    return top_val, [
        i
        for i, r in enumerate(feats)
        if (r.get(("ins", pos), "") == top_val if single else r.get(("ins", pos), "") != "")
    ]


def shifted_bonf_cutoff(
    n_clean: int, n_meta: int, small_max: int, small_binom: float
) -> float | None:
    """Bonferroni cutoff relaxed to ``small_binom`` below ``small_max`` reads."""
    return max(_BINOM_ALPHA / max(1, n_meta), small_binom) if n_clean < small_max else None


def col_candidate_minor(
    cons_base: str,
    c: Counter[Any],
    tot: int,
    req: int,
    qc_residual_af: float,
    gap_af: float,
    isolated_gap: bool,
) -> tuple[str, bool] | None:
    """Return ``(minor_base, is_isolated_gap)`` when a column site clears its minor floor."""
    for base, cnt in c.most_common():
        if base == cons_base:
            continue
        if base == "-" and isolated_gap:
            return (str(base), True) if cnt >= req and cnt / tot >= gap_af else None
        return (str(base), False) if cnt / tot >= qc_residual_af or cnt >= req else None
    return None


def expected_run_lens_map(
    cons: str,
    bounds: list[int],
    site_units: dict[Site, int],
    meta: dict[Site, tuple[str, int]],
    allowed_units: dict[int, frozenset[str]],
    min_len: int,
    runs_fn: Callable[[str, int], list[tuple[int, int, str]]],
) -> dict[Site, frozenset[int]]:
    """Map each run site in ``cons`` to run lengths present at that locus in parent templates."""
    unit_runs: dict[str, list[tuple[int, int, str]]] = {}
    out: dict[Site, frozenset[int]] = {}
    for site, (base, ref_len) in meta.items():
        r_idx = site_units[site]
        if not (allowed := allowed_units.get(r_idx)):
            out[site] = frozenset({ref_len})
            continue
        l_st, left_b = site[1] - bounds[r_idx], cons[site[1] - 1] if site[1] > bounds[r_idx] else ""
        lens = {ref_len}
        for cand in allowed:
            for c_st, c_en, c_base in unit_runs.setdefault(cand, runs_fn(cand, min_len)):
                if (
                    c_base == base
                    and abs(c_st - l_st) <= 4
                    and (l_st == 0 or c_st == 0 or cand[c_st - 1] == left_b)
                ):
                    lens.add(c_en - c_st)
        out[site] = frozenset(lens)
    return out


def flex_unit_indices(units: Sequence[str], terminal_units: int, unit_bp: int) -> list[int]:
    """Return interior indices of ``units`` with canonical length ``unit_bp``."""
    lo = terminal_units if len(units) > 2 * terminal_units else 0
    return [i for i in range(lo, len(units) - lo) if len(units[i]) == unit_bp]


def add_allowed_unit_shifts(
    allowed: dict[int, set[str]],
    u: Sequence[str],
    flex: Sequence[int],
    delta_units: int,
    target_count: int,
) -> bool:
    """Populate per-slot allowed parent unit sequences for ``delta_units`` in {-1, -2, +1}."""
    if delta_units == -1 and flex:
        f_lo, f_hi = flex[0], flex[-1]
        for r in range(target_count):
            if f_hi > r:
                allowed[r].add(u[r])
            if f_lo <= r:
                allowed[r].add(u[r + 1])
        return True
    if delta_units == -2 and len(flex) >= 2:
        f0, f1, f_n2, f_n1 = flex[0], flex[1], flex[-2], flex[-1]
        for r in range(target_count):
            if f_n2 > r:
                allowed[r].add(u[r])
            if f0 <= r and f_n1 > r + 1:
                allowed[r].add(u[r + 1])
            if f1 <= r + 1:
                allowed[r].add(u[r + 2])
        return True
    if delta_units == 1 and flex:
        f_lo, f_hi = flex[0], flex[-1]
        for r in range(target_count):
            if r < len(u) and f_hi >= r:
                allowed[r].add(u[r])
            if r >= 1 and f_lo < r:
                allowed[r].add(u[r - 1])
        return True
    return False


def merge_shift_windows(
    compat_longs: Sequence[Sequence[int]], raw_wins: Sequence[tuple[int, int]], delta_units: int
) -> tuple[tuple[int, int, int, int], ...]:
    """Merge overlapping inherited-long windows and compute (lo, hi, min_c, max_c) specs."""
    merged: list[list[int]] = []
    for lo_w, hi_w in sorted(raw_wins):
        if merged and lo_w <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], hi_w)
        else:
            merged.append([lo_w, hi_w])
    specs: list[tuple[int, int, int, int]] = []
    for lo_w, hi_w in merged:
        lo_s = max(0, lo_w - max(0, delta_units))
        hi_s = hi_w - min(0, delta_units)
        counts = [sum(lo_s <= k <= hi_s for k in lk) for lk in compat_longs]
        specs.append((lo_w, hi_w, min(counts), max(counts)))
    return tuple(specs)


def best_parent_unit_template(
    s_units: Sequence[str], u_units: Sequence[str], delta_units: int, flex: Sequence[int]
) -> list[str] | None:
    """Return the slippage unit sequence of ``u_units`` maximizing unit matches to ``s_units``."""
    if delta_units == -1 and flex:
        i = max(
            flex,
            key=lambda idx: sum(s_units[r] == u_units[r + (r >= idx)] for r in range(len(s_units))),
        )
        return [*u_units[:i], *u_units[i + 1 :]]
    if delta_units == 1 and flex:
        i = max(
            flex,
            key=lambda idx: sum(s_units[r] == u_units[r - (r > idx)] for r in range(len(s_units))),
        )
        return [*u_units[: i + 1], u_units[i], *u_units[i + 1 :]]
    if delta_units == -2 and len(flex) >= 2:
        flex_set, k_len, neg = set(flex), len(s_units), -(10**9)
        dp, back = [[neg, neg, neg] for _ in range(k_len + 1)], {}
        dp[0][0] = 0
        for r in range(k_len + 1):
            for sk in range(3):
                if (cur := dp[r][sk]) == neg:
                    continue
                if sk < 2 and (r + sk) in flex_set and cur > dp[r][sk + 1]:
                    dp[r][sk + 1], back[(r, sk + 1)] = cur, (r, sk)
                if (
                    r < k_len
                    and (r + sk) < len(u_units)
                    and (sc := cur + int(s_units[r] == u_units[r + sk])) > dp[r + 1][sk]
                ):
                    dp[r + 1][sk], back[(r + 1, sk)] = sc, (r, sk)
        skipped: set[int] = set()
        r, sk = k_len, 2
        while (r, sk) != (0, 0):
            pr, psk = back[(r, sk)]
            if psk < sk:
                skipped.add(pr + psk)
            r, sk = pr, psk
        return [u_units[idx] for idx in range(len(u_units)) if idx not in skipped]
    return None
