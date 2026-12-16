"""Pure-stdlib statistical and binomial helpers for hybrid QC."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass, field
from typing import Any

from muc_one_span.settings import HybridSettings

Site = tuple[str, int]
_BINOM_ALPHA = 0.01
_RUN_MINOR_MIN_RATIO = 2.5
_MIN_RUN_SITES_READS = 3
_SMALL_SHADOW_MAX = 20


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
        lower = sum(_binom_term(log_n, log_p, log_q, n, i) for i in range(k))
        return max(0.0, min(1.0, 1.0 - lower))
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
    """True when ``cnt/tot`` clears ratio and floor bounds and binomial upper tail <= ``alpha``."""
    return (
        tot > 0 and cnt / tot >= max(ratio * bg, af_min) and binom_upper_tail(cnt, tot, bg) <= alpha
    )


def minor_read_floor(tot: int, settings: HybridSettings) -> int:
    """Minimum read count required to examine a minor observation at depth ``tot``."""
    if tot <= _SMALL_SHADOW_MAX:
        return min(tot, max(_MIN_RUN_SITES_READS, math.ceil(settings.het_af_min * tot)))
    return max(settings.phase_min_minor_reads, math.ceil(settings.het_af_min * tot))
