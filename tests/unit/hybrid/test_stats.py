"""Unit tests for pure-stdlib hybrid statistical primitives (``hybrid.stats``)."""

from __future__ import annotations

import math
from collections import Counter

import pytest

from muc_one_span.hybrid import slippage_qc, stats
from muc_one_span.hybrid.stats import (
    PooledLooRates,
    binom_upper_tail,
    clopper_pearson_ci,
    pooled_loo_bg,
)


def test_binom_upper_tail_boundary_precedence_and_exact_values() -> None:
    """k > n MUST return 0.0 even when p >= 1.0; k <= 0 returns 1.0 even when p <= 0.0."""
    assert binom_upper_tail(11, 10, 1.0) == 0.0
    assert binom_upper_tail(1, 0, 1.0) == 0.0
    assert binom_upper_tail(11, 10, 0.5) == 0.0
    assert binom_upper_tail(0, 10, 0.0) == 1.0
    assert binom_upper_tail(0, 0, 0.0) == 1.0
    assert binom_upper_tail(-1, 5, 0.2) == 1.0
    assert binom_upper_tail(10, 10, 1.0) == 1.0
    assert binom_upper_tail(3, 10, 0.0) == 0.0

    expected_upper = sum(math.comb(14, i) * (0.05**i) * (0.95 ** (14 - i)) for i in range(4, 15))
    assert math.isclose(binom_upper_tail(4, 14, 0.05), expected_upper, rel_tol=1e-9)

    expected_comp = sum(math.comb(20, i) * (0.6**i) * (0.4 ** (20 - i)) for i in range(3, 21))
    assert math.isclose(binom_upper_tail(3, 20, 0.6), expected_comp, rel_tol=1e-9)

    # Overflow safety at high depth (n = 5000 exceeds float64 comb * pow intermediate bounds).
    p_mid = binom_upper_tail(2500, 5000, 0.5)
    assert 0.49 < p_mid < 0.52
    assert binom_upper_tail(1, 5000, 0.5) == pytest.approx(1.0, abs=1e-12)


def test_clopper_pearson_ci_edges_inversion_and_symmetry() -> None:
    assert clopper_pearson_ci(0, 0) == (0.0, 1.0)

    lo0, hi0 = clopper_pearson_ci(0, 10, alpha=0.05)
    assert lo0 == 0.0
    assert math.isclose(hi0, 1.0 - (0.025 ** (1.0 / 10.0)), rel_tol=1e-12)

    lon, hin = clopper_pearson_ci(10, 10, alpha=0.05)
    assert hin == 1.0
    assert math.isclose(lon, 0.025 ** (1.0 / 10.0), rel_tol=1e-12)

    lo1, hi1 = clopper_pearson_ci(1, 1, alpha=0.05)
    assert math.isclose(lo1, 0.025, rel_tol=1e-12)
    assert hi1 == 1.0

    lo, hi = clopper_pearson_ci(7, 40, alpha=0.05)
    assert math.isclose(binom_upper_tail(7, 40, lo), 0.025, abs_tol=1e-12)
    assert math.isclose(1.0 - binom_upper_tail(8, 40, hi), 0.025, abs_tol=1e-12)

    lo_s, hi_s = clopper_pearson_ci(33, 40, alpha=0.05)
    assert math.isclose(lo_s, 1.0 - hi, rel_tol=1e-12)
    assert math.isclose(hi_s, 1.0 - lo, rel_tol=1e-12)

    lo_99, hi_99 = clopper_pearson_ci(7, 40, alpha=0.01)
    lo_90, hi_90 = clopper_pearson_ci(7, 40, alpha=0.10)
    assert lo_99 < lo < lo_90 < 7 / 40 < hi_90 < hi < hi_99


@pytest.mark.parametrize(
    ("k", "n", "alpha"),
    [(-1, 5, 0.05), (6, 5, 0.05), (1, -1, 0.05), (1, 5, 0.0), (1, 5, 1.0), (1, 5, -0.1)],
)
def test_clopper_pearson_ci_rejects_invalid_arguments(k: int, n: int, alpha: float) -> None:
    with pytest.raises(ValueError):
        clopper_pearson_ci(k, n, alpha=alpha)


def test_pooled_loo_bg_and_table_and_slippage_qc_reexports() -> None:
    rates = PooledLooRates()
    for _ in range(3):
        rates.add_class("C", 7, 20)
    rates.add_obs("C", 7, 1, 9)
    for _ in range(2):
        rates.add_class("C", 4, 20)
    rates.add_obs("C", 4, 1, 1)
    rates.add_class("C", 10, 20)
    rates.add_obs("C", 10, 1, 4)

    assert math.isclose(rates.bg("C", 7, 1, 4, 20), 5.5 / 41.0)
    assert math.isclose(rates.bg("C", 10, 1, 4, 20), 9.5 / 61.0)
    assert (
        pooled_loo_bg(
            "A",
            4,
            1,
            1,
            20,
            Counter({("A", 4): 1}),
            Counter({("A", 4): 20}),
            Counter(),
            Counter({"A": 20}),
            Counter(),
        )
        == 0.0
    )
    assert slippage_qc._binom_upper_tail is stats.binom_upper_tail
    assert slippage_qc._pooled_loo_bg is stats.pooled_loo_bg


def test_unit_shift_combinatorics_and_2skip_template() -> None:
    from muc_one_span.hybrid import slippage_parent

    units = ["P0", "P1", "U0", "U1", "U2", "U3", "U4", "Q0", "Q1"]
    flex = slippage_parent.flex_unit_indices(["P0", "P1", "AAAA", "BBBB", "CCCC", "Q0", "Q1"], 2, 4)
    assert flex == [2, 3, 4]

    allowed_m1: dict[int, set[str]] = {r: set() for r in range(8)}
    assert slippage_parent.add_allowed_unit_shifts(allowed_m1, units, [2, 3, 4, 5, 6], -1, 8)
    assert allowed_m1[2] == {"U0", "U1"}
    assert allowed_m1[0] == {"P0"}

    # Non-contiguous 2-skip DP recovers exact U0 + U2 + U4 when U1 and U3 were deleted.
    u_parent = ["P0", "P1", "U0", "U1", "U2", "U3", "U4", "Q0", "Q1"]
    s_noncontig = ["P0", "P1", "U0", "U2", "U4", "Q0", "Q1"]
    assert (
        slippage_parent.best_parent_unit_template(s_noncontig, u_parent, -2, [2, 3, 4, 5, 6])
        == s_noncontig
    )
    assert slippage_parent.best_parent_unit_template(
        ["P0", "P1", "U0", "U0", "U1", "Q0", "Q1"], ["P0", "P1", "U0", "U1", "Q0", "Q1"], 1, [2, 3]
    ) == ["P0", "P1", "U0", "U0", "U1", "Q0", "Q1"]
    assert slippage_parent.merge_shift_windows([[4], [4, 9]], [(3, 4), (4, 5), (8, 9)], -1) == (
        (3, 5, 1, 1),
        (8, 9, 0, 1),
    )


def test_inherited_long_window_excess_catches_excess_and_missing_long_runs() -> None:
    from muc_one_span.hybrid import slippage_parent
    from muc_one_span.settings import HybridSettings

    s = HybridSettings()
    s15, s5 = ("run", 952), ("run", 352)
    meta = {s15: ("C", 8), s5: ("C", 7)}
    site_units = {s15: 15, s5: 5}
    exp = {s15: frozenset({7, 8}), s5: frozenset({7})}

    # 51 WT/C8 shifted reads (30 with C8@15 & 0@16, 21 with C7@15 & 1@16) + 9 with BOTH -> caught via extra_long_reads.
    clean = (
        [{s15: 8, s5: 7} for _ in range(30)]
        + [{s15: 7, s5: 7} for _ in range(21)]
        + [{s15: 8, s5: 7} for _ in range(9)]
    )
    extra = {16: set(range(30, 60))}
    assert slippage_parent.inherited_long_window_excess(
        ((15, 16, 1, 1),), site_units, meta, clean, exp, s, extra_long_reads=extra
    )
    # Without the 9 double-C8 reads, pure parent shift (max 1 per read) passes cleanly.
    assert not slippage_parent.inherited_long_window_excess(
        ((15, 16, 1, 1),),
        site_units,
        meta,
        clean[:51],
        exp,
        s,
        extra_long_reads={16: set(range(30, 51))},
    )
    # Missing inherited C8/C10 (min_long=1, >=80% have 0 long runs) is flagged.
    clean_missing = [{s15: 7, s5: 7} for _ in range(50)]
    assert slippage_parent.inherited_long_window_excess(
        ((15, 16, 1, 1),), site_units, meta, clean_missing, exp, s
    )


def test_plus1_unit_shift_and_parent_unit_match_c8_carryover_block() -> None:
    """+1u add_allowed_unit_shifts safely extends to target_u=len(u)+1; C8 carryover blocks match."""
    from muc_one_span.hybrid import slippage_parent
    from muc_one_span.hybrid.align import global_columns

    units = ["P0", "P1", "AAAA", "BBBB", "Q0", "Q1"]
    allowed_p1: dict[int, set[str]] = {r: set() for r in range(7)}
    assert slippage_parent.add_allowed_unit_shifts(allowed_p1, units, [2, 3], 1, 7)
    assert allowed_p1[6] == {"Q1"}

    u_c7 = "A" * 10 + "CCCCCCC" + "G" * 13
    u_c8 = "A" * 10 + "CCCCCCCC" + "G" * 12
    u_alt = "T" * 10 + "CCCCCCC" + "G" * 13
    pm = slippage_parent.ParentSlippageModel({0: frozenset({u_c7, u_alt})}, ())
    projs = [global_columns(u_c8, u_c7) for _ in range(6)]
    assert not slippage_parent.parent_unit_match(
        u_c7, [u_c8] * 6, projs, ["+", "-"] * 3, [0, len(u_c7)], pm, 5, list(range(6))
    )
    projs_ok = [global_columns(u_alt, u_c7) for _ in range(6)]
    assert slippage_parent.parent_unit_match(
        u_c7, [u_alt] * 6, projs_ok, ["+", "-"] * 3, [0, len(u_c7)], pm, 5, list(range(6))
    )
