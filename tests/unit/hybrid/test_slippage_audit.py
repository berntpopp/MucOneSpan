"""Focused audit tests for slippage_qc small shadows and slippage claimed-read/lookup fixes."""

from __future__ import annotations

from dataclasses import replace

from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
from muc_one_span.hybrid.slippage import SLIPPAGE_REASON, recognise_slippage
from muc_one_span.hybrid.slippage_qc import shadow_heterogeneity
from muc_one_span.hybrid.spans import Anchors, SpanRead, categorize_reads
from muc_one_span.settings import HybridSettings
from tests.unit.hybrid import synth
from tests.unit.hybrid.synth import LAYOUT

S = HybridSettings()
ANCH = Anchors.from_dictionary(synth.RD, S, LAYOUT)
UNIT = ANCH.unit_bp
RSEQS = {s.upper() for s in synth.RD.repeats.values()}


def _rich_inner(n: int) -> list[str]:
    pattern = ["X", "X", "A", "X", "B", "X", "C", "X", "D", "X"]
    return [pattern[i % len(pattern)] for i in range(n)]


def _mutated_col(seq: str, pos: int) -> str:
    alt = "T" if seq[pos] != "T" else "A"
    return seq[:pos] + alt + seq[pos + 1 :]


def test_small_3_and_4_read_shadow_single_error_read_not_rejected() -> None:
    """A single sequencing error read (1/3 or 1/4) must not reject a small shadow peak."""
    from muc_one_span.hybrid.polish import _runs

    wt_m1 = synth.allele(_rich_inner(15))
    in_run = {i for s, e, _ in _runs(wt_m1, S.phase_run_min_len) for i in range(s, e)}
    pos = next(p for p in range(7 * UNIT + 5, 8 * UNIT - 5) if p not in in_run)
    err_seq = _mutated_col(wt_m1, pos)

    for total in (3, 4):
        one_err = [
            SpanRead(
                f"r{i}", err_seq if i == 0 else wt_m1, 30.0, "+" if i % 2 == 0 else "-", 0, "motif"
            )
            for i in range(total)
        ]
        het_one = shadow_heterogeneity(
            wt_m1, one_err, S, UNIT, repeat_seqs=RSEQS, allow_col_snps=False
        )
        assert het_one.col_hits == 0 and not het_one.flagged, (total, het_one)

        two_err = [
            SpanRead(
                f"e{i}", err_seq if i < 2 else wt_m1, 30.0, "+" if i % 2 == 0 else "-", 0, "motif"
            )
            for i in range(total)
        ]
        het_two = shadow_heterogeneity(
            wt_m1, two_err, S, UNIT, repeat_seqs=RSEQS, allow_col_snps=False
        )
        assert het_two.col_hits >= 1 and het_two.flagged, (total, het_two)


def test_second_verified_slippage_peak_excludes_previously_claimed_reads() -> None:
    """Previously claimed slippage reads cannot be reused to verify a second overlapping peak."""
    inner = _rich_inner(16)  # 25u parent
    parent_seq = synth.allele(inner)
    m1_seq = synth.allele(inner[:-1])  # 24u
    p_reads = [
        SpanRead(f"p{i}", parent_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif")
        for i in range(100)
    ]
    shared_m1 = [
        SpanRead(f"s{i}", m1_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(6)
    ]
    model = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(p_reads), list(p_reads))],
        rejected=[
            {
                "center_bp": float(len(m1_seq)),
                "units": 24,
                "support": 6,
                "reason": "support_below_threshold",
            },
            {
                "center_bp": float(len(m1_seq) + 4),
                "units": 24,
                "support": 6,
                "reason": "support_below_threshold",
            },
        ],
        short_products=[],
        unassigned=list(shared_m1),
        total=len(p_reads) + len(shared_m1),
    )
    call = recognise_slippage(
        model,
        p_reads + shared_m1,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
        run_flank_check=False,
    )
    # First peak claims all 6 reads; second peak sees 0 unclaimed reads (< SLIPPAGE_MIN_VERIFY_READS).
    assert call.relabeled == 1
    assert [r["reason"] for r in model.rejected] == [SLIPPAGE_REASON, "support_below_threshold"]


def test_multiple_rejected_peaks_sharing_parent_and_delta_fail_closed_and_keep_max_m1() -> None:
    """Multiple rejected (p_idx, -1) peaks must not overwrite each other in by_pd or v_m1."""
    inner = _rich_inner(16)  # 25u parent
    parent_seq = synth.allele(inner)
    m1_seq = synth.allele(inner[:-1])  # 24u (1440 bp)
    m2_seq = synth.allele(inner[:-2])  # 23u (1380 bp)
    p_reads = categorize_reads(synth.reads(parent_seq, 200, err=0.005, seed=11), ANCH, S).spanning

    # Case A: peak 1 at (0, -1) verifies (8 reads), peak 2 at (0, -1) fails (0 unclaimed reads).
    # Because an unverified (0, -1) entry remains, a -2u peak must fail closed (not relabelled).
    m1_reads = [
        SpanRead(f"m1_{i}", m1_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(8)
    ]
    m2_reads = [
        SpanRead(f"m2_{i}", m2_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(5)
    ]
    model_fail_closed = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(p_reads), list(p_reads))],
        rejected=[
            {
                "center_bp": float(len(m1_seq)),
                "units": 24,
                "support": 8,
                "reason": "support_below_threshold",
            },
            {
                "center_bp": float(len(m1_seq) + 2),
                "units": 24,
                "support": 8,
                "reason": "support_below_threshold",
            },
            {
                "center_bp": float(len(m2_seq)),
                "units": 23,
                "support": 5,
                "reason": "support_below_threshold",
            },
        ],
        short_products=[],
        unassigned=list(m1_reads + m2_reads),
        total=len(p_reads) + len(m1_reads) + len(m2_reads),
    )
    call_a = recognise_slippage(
        model_fail_closed,
        p_reads + m1_reads + m2_reads,
        replace(S, slippage_max_parent_frac_minus2=0.10),
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
        run_flank_check=False,
    )
    assert call_a.relabeled == 1
    assert model_fail_closed.rejected[2]["reason"] == "support_below_threshold"

    # Case B (reverse order in model.rejected): peak at center_bp - 20 has 0 reads (fails),
    # peak at center_bp has 8 reads (verifies); by_pd must retain BOTH so -2u stays fail-closed.
    model_rev = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(p_reads), list(p_reads))],
        rejected=[
            {
                "center_bp": float(len(m1_seq) - 20),
                "units": 24,
                "support": 4,
                "reason": "support_below_threshold",
            },
            {
                "center_bp": float(len(m1_seq)),
                "units": 24,
                "support": 8,
                "reason": "support_below_threshold",
            },
            {
                "center_bp": float(len(m2_seq)),
                "units": 23,
                "support": 5,
                "reason": "support_below_threshold",
            },
        ],
        short_products=[],
        unassigned=list(m1_reads + m2_reads),
        total=len(p_reads) + len(m1_reads) + len(m2_reads),
    )
    # Peak 1 (center - 20) claims all 8 reads (within its 0.48u core window), leaving peak 2
    # with 0 unclaimed reads; by_pd keeps both so -2u stays fail-closed.
    call_b = recognise_slippage(
        model_rev,
        p_reads + m1_reads + m2_reads,
        replace(S, slippage_max_parent_frac_minus2=0.10),
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
        run_flank_check=False,
    )
    assert call_b.relabeled == 1
    assert model_rev.rejected[0]["reason"] == SLIPPAGE_REASON
    assert model_rev.rejected[1]["reason"] == "support_below_threshold"
    assert model_rev.rejected[2]["reason"] == "support_below_threshold"


def test_slippage_cap_uses_full_core_before_claimed_read_removal() -> None:
    """Previously claimed reads must not loosen the parent-fraction cap on a second peak."""
    inner = _rich_inner(16)  # 25u parent
    parent_seq = synth.allele(inner)
    m1_seq = synth.allele(inner[:-1])  # 24u (1440 bp)
    p_reads = [
        SpanRead(f"p{i}", parent_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif")
        for i in range(100)
    ]
    # 5 reads already claimed in model.slippage_products + 5 unclaimed = 10 full_core reads.
    # With cap=0.08 (8 reads max for 100-read parent): full_core (10) > 8 must fail closed even
    # though unclaimed core (5) <= 8.
    claimed_reads = [
        SpanRead(f"c{i}", m1_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(5)
    ]
    unclaimed_reads = [
        SpanRead(f"u{i}", m1_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(5)
    ]
    from muc_one_span.hybrid.slippage import verify_slippage_with_parents

    model = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(p_reads), list(p_reads))],
        rejected=[
            {
                "center_bp": float(len(m1_seq)),
                "units": 24,
                "support": 10,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=list(unclaimed_reads),
        slippage_products=list(claimed_reads),
        total=len(p_reads) + 10,
    )
    strict = replace(S, slippage_max_parent_frac_minus1=0.08, slippage_max_parent_frac_minus2=0.04)
    call = verify_slippage_with_parents(
        model,
        p_reads + claimed_reads + unclaimed_reads,
        {0: [parent_seq]},
        strict,
        UNIT,
        repeat_dict=synth.RD,
        run_flank_check=False,
    )
    assert call.relabeled == 0
    assert model.rejected[0]["reason"] == "support_below_threshold"
