"""Stutter-aware run-site rules of the phase site table, on exact site tables.

The tables are built by hand (no alignment), so every read count is exact: ten peer C
runs of the consensus length show the stutter background, and one target C run
carries a minor length at a chosen share.
"""

from __future__ import annotations

import dataclasses
import math
from statistics import NormalDist
from typing import Any

import pytest

from muc_one_span.hybrid.phase_sites import candidates
from muc_one_span.hybrid.run_strand import run_mixture, share_lower_bound, shift_profiles
from muc_one_span.settings import HybridSettings

S = HybridSettings()
LENGTH = 6  # consensus length of every run in the table (a C6 run)
PEERS = [("run", 100 * k) for k in range(1, 11)]
TARGET = ("run", 2000)
META = dict.fromkeys([*PEERS, TARGET], ("C", LENGTH))
PERIOD = 100  # read-pattern period: shares below are in reads per PERIOD
STUTTER = 5  # per PERIOD reads, a peer run is read one base long, and as many one short
FLOOR = round(S.het_af_min * PERIOD)
# Observed just above het_af_min, but below it once the insertion stutter is removed.
LOW = FLOOR + 1
# Clearly above het_af_min after deconvolution.
HIGH = FLOOR + 2 * STUTTER


def _peer(j: int) -> int:
    k = j % PERIOD
    return LENGTH + 1 if k < STUTTER else LENGTH - 1 if k < 2 * STUTTER else LENGTH


def _table(
    minor_share: dict[str, int], n_reads: dict[str, int]
) -> tuple[list[dict[Any, Any]], list[str]]:
    """Reads per strand; the target shows LENGTH + 1 in ``minor_share`` of each PERIOD."""
    feats, strands = [], []
    for strand, n in n_reads.items():
        for j in range(n):
            f: dict[Any, Any] = {site: _peer(j + 7 * i) for i, site in enumerate(PEERS)}
            k = j % PERIOD
            share = minor_share[strand]
            f[TARGET] = LENGTH + 1 if k < share else LENGTH - 1 if k < share + STUTTER else LENGTH
            feats.append(f)
            strands.append(strand)
    return feats, strands


def _target_kept(feats: list[dict[Any, Any]], strands: list[str]) -> bool:
    return any(c["site"] == TARGET for c in candidates(feats, strands, META, S))


def test_minor_share_is_deconvolved_from_stutter() -> None:
    """Observed above het_af_min, but below it once the insertion stutter is removed."""
    both = {"+": 2 * PERIOD, "-": 2 * PERIOD}
    low = _table({"+": LOW, "-": LOW}, both)
    weight, p = run_mixture(*low, META, TARGET, (LENGTH, LENGTH + 1), S)
    assert weight < S.het_af_min < LOW / PERIOD and p == pytest.approx(1.0)
    assert not _target_kept(*low)
    assert _target_kept(*_table({"+": HIGH, "-": HIGH}, both))


def test_minor_absent_from_a_small_strand_is_rejected() -> None:
    """Too few "-" reads for a significant likelihood-ratio test, but none show the minor."""
    n_minus = S.hp_min_strand_reads
    feats, strands = _table({"+": HIGH, "-": 0}, {"+": 2 * PERIOD, "-": n_minus})
    _weight, p = run_mixture(feats, strands, META, TARGET, (LENGTH, LENGTH + 1), S)
    assert p >= S.phase_strand_bias_alpha  # the likelihood-ratio test alone would keep it
    assert not _target_kept(feats, strands)


def test_run_without_peers_uses_the_column_rules() -> None:
    """A run whose base forms no other run has no stutter model: counts are tested as is."""
    lone = {**META, TARGET: ("A", LENGTH)}
    feats, strands = _table({"+": HIGH, "-": HIGH}, {"+": 2 * PERIOD, "-": 2 * PERIOD})
    assert any(c["site"] == TARGET for c in candidates(feats, strands, lone, S))


def test_error_profile_width_is_its_own_setting() -> None:
    """Length errors are capped at phase_run_error_cap, not at the run-length cap."""
    s = dataclasses.replace(S, phase_run_error_cap=STUTTER)
    feats, strands = _table({"+": HIGH, "-": HIGH}, {"+": PERIOD, "-": PERIOD})
    profile = shift_profiles(feats, strands, META, TARGET, LENGTH, s)
    assert {len(v) for v in profile.values()} == {2 * STUTTER + 1} != {2 * S.hp_max_run_len + 1}


def test_share_lower_bound_is_a_one_sided_likelihood_bound() -> None:
    """Binomial counts: the bound drops the log-likelihood by z**2 / 2 below its maximum."""
    n, k = PERIOD, HIGH
    obs = [(1.0, 0.0)] * k + [(0.0, 1.0)] * (n - k)
    alpha = S.phase_single_event_alpha
    lo = share_lower_bound(obs, alpha)

    def loglik(f: float) -> float:
        return k * math.log(f) + (n - k) * math.log(1 - f)

    z = NormalDist().inv_cdf(1 - alpha)
    assert 0 < lo < k / n
    assert loglik(k / n) - loglik(lo) == pytest.approx(z * z / 2)
    assert share_lower_bound(obs, alpha / 10) < lo < share_lower_bound(obs, 1 / 2) + 1 / n
    assert share_lower_bound([(0.0, 1.0)] * n, alpha) == 0.0


def test_loglik_handles_zero_probability_boundaries_without_domain_error() -> None:
    from muc_one_span.hybrid.run_strand import _loglik

    assert _loglik([(1.0, 0.0)], 0.0) == -math.inf
    assert _loglik([(0.0, 1.0)], 1.0) == -math.inf
    assert _loglik([(0.0, 0.0)], 0.5) == -math.inf


def test_shift_profile_table_matches_direct_shift_profiles_bit_for_bit() -> None:
    """O(1) LOO ShiftProfileTable produces float-exact profiles and mixture results."""
    from muc_one_span.hybrid.run_strand import ShiftProfileTable

    mixed_meta = {
        **{p: ("C", LENGTH if i < 6 else LENGTH + 2) for i, p in enumerate(PEERS)},
        TARGET: ("C", LENGTH),
        ("run", 3000): ("G", 5),
        ("run", 3100): ("G", 7),
    }
    feats, strands = _table({"+": HIGH, "-": LOW}, {"+": 2 * PERIOD, "-": PERIOD})
    for idx, f in enumerate(feats):
        f[("run", 3000)] = 5 + (1 if idx % 11 == 0 else 0)
        if idx % 3 != 0:
            f[("run", 3100)] = 7 - (1 if idx % 7 == 0 else 0)
        # Drop an occasional peer observation to exercise missing entries.
        if idx % 13 == 0:
            f.pop(PEERS[0], None)

    table = ShiftProfileTable(feats, strands, mixed_meta, S)
    for site in (TARGET, PEERS[0], PEERS[7], ("run", 3000), ("run", 3100)):
        base_len = mixed_meta[site][1]
        for query_len in (base_len, base_len + 1, base_len + 2, 9):
            direct = shift_profiles(feats, strands, mixed_meta, site, query_len, S)
            fast = shift_profiles(feats, strands, mixed_meta, site, query_len, S, table=table)
            assert fast == direct
        assert run_mixture(
            feats, strands, mixed_meta, site, (base_len, base_len + 1), S, table=table
        ) == run_mixture(feats, strands, mixed_meta, site, (base_len, base_len + 1), S)


@pytest.mark.parametrize("bad_alpha", [0.0, -0.05, 0.5001, 0.95, 1.0, math.nan, math.inf, True])
def test_share_lower_bound_rejects_alpha_outside_half_interval(bad_alpha: Any) -> None:
    from muc_one_span.hybrid.run_strand import share_lower_bound_weighted

    obs = [(1.0, 0.0)] * 20 + [(0.0, 1.0)] * 80
    with pytest.raises(ValueError, match="alpha"):
        share_lower_bound(obs, bad_alpha)
    with pytest.raises(ValueError, match="alpha"):
        share_lower_bound([], bad_alpha)
    with pytest.raises(ValueError, match="alpha"):
        share_lower_bound_weighted([((1.0, 0.0), 20), ((0.0, 1.0), 80)], bad_alpha)
