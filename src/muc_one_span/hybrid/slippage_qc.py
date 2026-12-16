"""Single-pass shadow and flank-band heterogeneity QC for PCR slippage verification.

Reuses ``phase_sites.features(..., clean=..., impure=...)`` in a single alignment pass
to detect stacked pathogenic mosaics hiding inside whole-unit PCR slippage shadows or
parent flank bands across all four mutation classes:
  - column SNPs / deletions (e.g. ``delGCCCA``, ``del18_31``),
  - insertion slots (e.g. ``dupA``, ``ins16bp``, ``ins25bp``, ``insA_pos54``),
  - clean homopolymer run minorities (e.g. ``dupC``, ``insCCCC``, ``insC_pos23``), and
  - bounded-impure within-run minorities (e.g. ``insG``, ``delinsAT``, ``insG_pos54``).
"""

from __future__ import annotations

import math
import statistics
from collections import Counter, defaultdict
from collections.abc import Sequence
from typing import NamedTuple

from muc_one_span.hybrid.phase_sites import Site, features, site_counts
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.settings import HybridSettings

SLIPPAGE_MIN_VERIFY_READS = 3
SLIPPAGE_RUN_MINOR_ALPHA = 0.001
SLIPPAGE_RUN_MINOR_BG_FLOOR = 0.02
SLIPPAGE_RUN_MINOR_MIN_RATIO = 2.5
SLIPPAGE_CANONICAL_MAX_RUN = 7


class ShadowHet(NamedTuple):
    """Single-pass heterogeneity summary over a shadow or flank read group."""

    col_hits: int
    ins_hit: bool
    clean_run_hit: bool
    clean_long_run_positions: tuple[int, ...]
    impure_run_hit: bool

    @property
    def any_hit(self) -> bool:
        return self.col_hits > 0 or self.ins_hit or self.clean_run_hit or self.impure_run_hit


def _binom_upper_tail(k: int, n: int, p: float) -> float:
    """Exact P(Bin(n, p) >= k) for modest verification sample sizes."""
    if k <= 0 or p >= 1.0:
        return 1.0
    if k > n or p <= 0.0:
        return 0.0
    q = 1.0 - p
    return min(1.0, sum(math.comb(n, i) * (p**i) * (q ** (n - i)) for i in range(k, n + 1)))


def _is_peer_excess(
    cnt: int, total: int, observed: Sequence[float], n_class: int, bonf_alpha: float
) -> bool:
    """True when ``cnt / total`` significantly exceeds leave-one-out peer median background."""
    rate = cnt / total
    others = list(observed)
    if rate in others:
        others.remove(rate)
    zeros = max(0, (n_class - 1) - len(others))
    peer_bg = float(statistics.median([0.0] * zeros + others)) if (zeros + len(others)) else 0.0
    p_bg = max(peer_bg, SLIPPAGE_RUN_MINOR_BG_FLOOR)
    return (
        rate >= SLIPPAGE_RUN_MINOR_MIN_RATIO * p_bg
        and _binom_upper_tail(cnt, total, p_bg) < bonf_alpha
    )


def shadow_heterogeneity(
    cons: str, sampled: Sequence[SpanRead], settings: HybridSettings
) -> ShadowHet:
    """Single-pass column, insertion, clean-run, and impure-run heterogeneity check."""
    if not sampled:
        return ShadowHet(0, False, False, (), False)
    clean: list[dict[Site, int]] = []
    impure: list[dict[Site, int]] = []
    feats, meta = features(cons, [sp.seq for sp in sampled], settings, clean=clean, impure=impure)
    min_r = settings.phase_min_minor_reads

    col_hits = 0
    ins_hit = False
    for (kind, pos), c in site_counts(feats).items():
        tot = sum(c.values())
        if not tot:
            continue
        if kind == "col":
            for base, cnt in c.most_common():
                if base == cons[pos]:
                    continue
                if cnt / tot >= settings.qc_residual_af or (
                    cnt >= min_r and cnt / tot >= settings.het_af_min
                ):
                    col_hits += 1
                break
        elif kind == "ins":
            non_empty = tot - c.get("", 0)
            if non_empty >= max(min_r, math.ceil(settings.het_af_min * tot)) or (
                tot < 20
                and non_empty >= SLIPPAGE_MIN_VERIFY_READS
                and non_empty / tot >= settings.qc_residual_af
            ):
                ins_hit = True

    if not meta or len(sampled) < min_r:
        return ShadowHet(col_hits, ins_hit, False, (), False)

    clean_counts: dict[Site, Counter[int]] = {site: Counter() for site in meta}
    for row in clean:
        for site, obs_len in row.items():
            clean_counts[site][obs_len] += 1
    impure_counts = Counter(site for row in impure for site in row)

    clean_peers: dict[tuple[str, int, int], list[float]] = defaultdict(list)
    impure_peers: dict[tuple[str, int], list[float]] = defaultdict(list)
    clean_classes: Counter[tuple[str, int]] = Counter()
    bounded_classes: Counter[tuple[str, int]] = Counter()
    per_site: list[tuple[Site, str, int, int, int, int]] = []
    for site, (base, ref_len) in meta.items():
        c_tot = sum(clean_counts[site].values())
        i_tot = impure_counts.get(site, 0)
        b_tot = c_tot + i_tot
        per_site.append((site, base, ref_len, c_tot, i_tot, b_tot))
        clean_classes[(base, ref_len)] += int(c_tot > 0)
        bounded_classes[(base, ref_len)] += int(b_tot > 0)
        if c_tot >= min_r:
            for obs_len, cnt in clean_counts[site].items():
                if obs_len != ref_len:
                    clean_peers[(base, ref_len, obs_len - ref_len)].append(cnt / c_tot)
        if b_tot >= min_r and i_tot:
            impure_peers[(base, ref_len)].append(i_tot / b_tot)

    bonf_alpha = SLIPPAGE_RUN_MINOR_ALPHA / max(1, len(meta))
    af_floor = settings.het_af_min
    clean_run_hit = impure_run_hit = False
    clean_long_positions: list[int] = []
    for site, base, ref_len, c_tot, i_tot, b_tot in per_site:
        if c_tot >= min_r:
            min_minor = max(min_r, math.ceil(af_floor * c_tot))
            n_cls = clean_classes[(base, ref_len)]
            for obs_len, cnt in clean_counts[site].items():
                if (
                    obs_len != ref_len
                    and cnt >= min_minor
                    and _is_peer_excess(
                        cnt,
                        c_tot,
                        clean_peers[(base, ref_len, obs_len - ref_len)],
                        n_cls,
                        bonf_alpha,
                    )
                ):
                    clean_run_hit = True
                    if (
                        ref_len == SLIPPAGE_CANONICAL_MAX_RUN
                        and obs_len > ref_len
                        and (obs_len - ref_len) % 3 != 0
                    ):
                        clean_long_positions.append(site[1])
        if (
            b_tot >= min_r
            and i_tot >= max(min_r, math.ceil(af_floor * b_tot))
            and _is_peer_excess(
                i_tot,
                b_tot,
                impure_peers[(base, ref_len)],
                bounded_classes[(base, ref_len)],
                bonf_alpha,
            )
        ):
            impure_run_hit = True
    return ShadowHet(col_hits, ins_hit, clean_run_hit, tuple(clean_long_positions), impure_run_hit)
