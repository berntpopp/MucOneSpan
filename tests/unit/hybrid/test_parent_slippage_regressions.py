"""Regression tests for 0-FN low-AF shadow mosaic detection and WT parent slippage controls."""

from __future__ import annotations

import random

import pytest

from muc_one_span.config import apply_mutation
from muc_one_span.hybrid.align import rc
from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
from muc_one_span.hybrid.slippage import SLIPPAGE_REASON, verify_slippage_with_parents
from muc_one_span.hybrid.spans import ReadRecord, SpanRead, categorize_reads
from tests.unit.hybrid import synth
from tests.unit.hybrid import test_run_site_safety as rss
from tests.unit.hybrid.test_slippage import ANCH, ERR, UNIT, S, _rich_inner


def _shaped_spans(seq: str, n: int, seed: int, shape: str | None, err: float) -> list[SpanRead]:
    if shape is None:
        return categorize_reads(synth.reads(seq, n, err=err, seed=seed), ANCH, S).spanning
    rng = random.Random(seed)
    recs: list[ReadRecord] = []
    for i in range(n):
        st = "+" if rng.random() < 0.5 else "-"
        tm = rss._stutter(seq, rng, rss.SHAPES[shape][st])
        r = synth.reads(tm, 1, err=err, seed=rng.randrange(1 << 30), strand_mix=False)[0]
        recs.append(ReadRecord(f"r{seed}_{i}", r.seq if st == "+" else rc(r.seq), r.qual))
    return categorize_reads(recs, ANCH, S).spanning


def _poly_shadow(
    inner: list[str],
    n: int,
    seed: int,
    *,
    delta: int = -1,
    shape: str | None = None,
    err: float = ERR,
    skip_idx: int | None = None,
) -> list[SpanRead]:
    rng = random.Random(seed)
    choices = [j for j in range(len(inner)) if j != skip_idx]
    out: list[SpanRead] = []
    for i in range(n):
        drop = set(rng.sample(choices, abs(delta)))
        seq = synth.allele([u for k, u in enumerate(inner) if k not in drop])
        out.extend(_shaped_spans(seq, 1, seed * 1000 + i, shape, err))
    return out


def _build_m2_context(
    base: list[str],
    skip: int | None,
    shape: str | None,
    err: float,
    m1_seed: int,
    m2_spans: list[SpanRead],
) -> tuple[str, list[SpanRead], LengthModel]:
    p_seq = synth.allele(base)
    p_sp = _shaped_spans(p_seq, 1000 if shape == "ont_saturating_plus" else 800, 1, shape, err)
    m1_sp = _poly_shadow(base, 80, m1_seed, delta=-1, shape=shape, err=err, skip_idx=skip)
    m = LengthModel(
        peaks=[LengthPeak(float(len(p_seq)), len(p_sp), list(p_sp))],
        rejected=[
            {
                "center_bp": float(len(p_seq) - UNIT),
                "units": 34,
                "support": len(m1_sp),
                "reason": "support_below_threshold",
            },
            {
                "center_bp": float(len(p_seq) - 2 * UNIT),
                "units": 33,
                "support": len(m2_spans),
                "reason": "support_below_threshold",
            },
        ],
        short_products=[],
        unassigned=[],
        total=len(p_sp) + len(m1_sp) + len(m2_spans),
    )
    return p_seq, p_sp + m1_sp + m2_spans, m


@pytest.mark.parametrize(
    (
        "case",
        "delta",
        "wt_n",
        "mos_n",
        "mut_name",
        "r_idx",
        "shape",
        "err",
        "parent_mode",
        "s_m1",
        "s_wt",
        "s_mos",
    ),
    [
        ("wt_15pct_dupc_e015", -1, 17, 3, "dupC", 5, None, ERR, "wt", 10, 10, 11),
        ("wt_14pct_dupc_e015", -1, 24, 4, "dupC", 5, None, ERR, "wt", 10, 2, 3),
        ("c8_14pct_dupc_u5_e015", -1, 24, 4, "dupC", 5, None, ERR, "c8", 10, 2, 3),
        (
            "wt_10pct_dupc_u1_ont_sat",
            -1,
            54,
            6,
            "dupC",
            1,
            "ont_saturating_plus",
            0.01,
            "wt",
            10,
            2,
            3,
        ),
        ("wt_10pct_dupc_ont_asym", -1, 54, 6, "dupC", 5, "ont_asymmetric", 0.01, "wt", 10, 2, 3),
        (
            "c8_10pct_dupc_ont_asym",
            -1,
            54,
            6,
            "dupC",
            5,
            "ont_asymmetric",
            0.01,
            "c8",
            10,
            203,
            303,
        ),
        (
            "c10_10pct_dupc_ont_asym",
            -1,
            54,
            6,
            "dupC",
            5,
            "ont_asymmetric",
            0.01,
            "c10",
            10,
            200,
            300,
        ),
        ("c8_10pct_dupc_e015", -1, 54, 6, "dupC", 5, None, ERR, "c8", 10, 2, 3),
        ("wt_10pct_dupa_e015", -1, 54, 6, "dupA", 5, None, ERR, "wt", 10, 2, 3),
        ("wt_10pct_delgccca_e015", -1, 54, 6, "delGCCCA", 5, None, ERR, "wt", 10, 2, 3),
        ("wt_10pct_insg_e015", -1, 54, 6, "insG", 5, None, ERR, "wt", 10, 2, 3),
        ("wt_m2_13pct_dupc_u10_e015", -2, 26, 4, "dupC", 10, None, ERR, "wt", 10, 200, 300),
        ("wt_m2_13pct_dupc_u5_e015", -2, 26, 4, "dupC", 5, None, ERR, "wt", 10, 200, 300),
        ("c10_m2_13pct_dupc_u5_e015", -2, 26, 4, "dupC", 5, None, ERR, "c10", 10, 200, 300),
        ("c8_m2_13pct_dupc_u5_e015", -2, 26, 4, "dupC", 5, None, ERR, "c8", 310, 200, 300),
        ("c10_m2_10pct_dupc_e015", -2, 54, 6, "dupC", 5, None, ERR, "c10", 10, 2, 3),
        # Extreme ont_saturating_plus (25.7% C8->C7 del + 14% C7->C8 ins) has ~10% SNR floor
        # for 6/60 -2u mosaics; 15% (9/60) stays gated while WT -1u resolves as pcr_slippage.
        (
            "wt_m2_15pct_dupc_ont_sat",
            -2,
            51,
            9,
            "dupC",
            5,
            "ont_saturating_plus",
            0.01,
            "wt",
            305,
            506,
            0,
        ),
    ],
)
def test_low_af_mosaic_in_polyclonal_shadow_never_dismissed(
    case: str,
    delta: int,
    wt_n: int,
    mos_n: int,
    mut_name: str,
    r_idx: int,
    shape: str | None,
    err: float,
    parent_mode: str,
    s_m1: int,
    s_wt: int,
    s_mos: int,
) -> None:
    """0-FN: 10%-15% mosaics in WT, C10, and C8 polyclonal shadows stay gate-relevant."""
    base = _rich_inner(26)
    skip = None
    if parent_mode in ("c10", "c8"):
        mut_key = "insCCC_benign" if parent_mode == "c10" else "dupC"
        tok = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations[mut_key]["changes"])
        base, skip = [*base[:11], tok, *base[12:]], 11
    mos_u = list(base[:delta])
    mos_u[r_idx] = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations[mut_name]["changes"])
    sh_sp = _poly_shadow(
        base, wt_n, s_wt, delta=delta, shape=shape, err=err, skip_idx=skip
    ) + _shaped_spans(synth.allele(mos_u), mos_n, s_mos, shape, err)
    if delta == -2:
        p_seq, all_sp, m = _build_m2_context(base, skip, shape, err, s_m1, sh_sp)
        call = verify_slippage_with_parents(m, all_sp, {0: [p_seq]}, S, UNIT, repeat_dict=synth.RD)
        assert call.relabeled == 1, case
        assert [r["reason"] for r in m.rejected] == [SLIPPAGE_REASON, "support_below_threshold"], (
            case
        )
        assert len(m.gate_relevant_rejections) == 1, case
        return
    p_seq = synth.allele(base)
    p_sp = _shaped_spans(p_seq, 400, 1, shape, err)
    m = LengthModel(
        peaks=[LengthPeak(float(len(p_seq)), len(p_sp), list(p_sp))],
        rejected=[
            {
                "center_bp": float(len(p_seq) + delta * UNIT),
                "units": round((len(p_seq) + delta * UNIT) / UNIT),
                "support": wt_n + mos_n,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=[],
        total=len(p_sp) + len(sh_sp),
    )
    call = verify_slippage_with_parents(
        m, p_sp + sh_sp, {0: [p_seq]}, S, UNIT, repeat_dict=synth.RD
    )
    assert call.relabeled == 0, case
    assert len(m.gate_relevant_rejections) == 1, case


@pytest.mark.parametrize(("parent_mode", "shadow_n"), [("wt", 60), ("c10", 60), ("wt", 20)])
def test_pure_wt_and_benign_c10_ont_sat_polyclonal_shadows_resolve(
    parent_mode: str, shadow_n: int
) -> None:
    """0-FP: pure WT and benign-C10 polyclonal -1u ONT saturating shadows still resolve."""
    base = _rich_inner(26)
    skip = None
    if parent_mode == "c10":
        tok = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations["insCCC_benign"]["changes"])
        base, skip = [*base[:11], tok, *base[12:]], 11
    p_seq = synth.allele(base)
    p_sp = _shaped_spans(p_seq, 400, 1, "ont_saturating_plus", 0.01)
    sh_sp = _poly_shadow(
        base, shadow_n, 2, delta=-1, shape="ont_saturating_plus", err=0.01, skip_idx=skip
    )
    m = LengthModel(
        peaks=[LengthPeak(float(len(p_seq)), len(p_sp), list(p_sp))],
        rejected=[
            {
                "center_bp": float(len(p_seq) - UNIT),
                "units": 34,
                "support": shadow_n,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=[],
        total=len(p_sp) + len(sh_sp),
    )
    call = verify_slippage_with_parents(
        m, p_sp + sh_sp, {0: [p_seq]}, S, UNIT, repeat_dict=synth.RD
    )
    assert call.relabeled == 1
    assert m.gate_relevant_rejections == []


@pytest.mark.parametrize(
    ("parent_mode", "shadow_n", "shape", "err", "s_m1", "s_m2"),
    [
        ("wt", 30, None, ERR, 10, 99),
        ("c10", 30, None, ERR, 10, 99),
        ("wt", 60, "ont_saturating_plus", 0.01, 305, 506),
    ],
)
def test_pure_wt_and_benign_c10_minus2u_with_minus1u_peak_both_resolve(
    parent_mode: str, shadow_n: int, shape: str | None, err: float, s_m1: int, s_m2: int
) -> None:
    """0-FP non-vacuous -2u control: pure WT/C10 -1u and -2u shadows both resolve as pcr_slippage."""
    base = _rich_inner(26)
    skip = None
    if parent_mode == "c10":
        tok = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations["insCCC_benign"]["changes"])
        base, skip = [*base[:11], tok, *base[12:]], 11
    m2_sp = _poly_shadow(base, shadow_n, s_m2, delta=-2, shape=shape, err=err, skip_idx=skip)
    p_seq, all_sp, m = _build_m2_context(base, skip, shape, err, s_m1, m2_sp)
    call = verify_slippage_with_parents(m, all_sp, {0: [p_seq]}, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 2
    assert [r["reason"] for r in m.rejected] == [SLIPPAGE_REASON, SLIPPAGE_REASON]
    assert m.gate_relevant_rejections == []
