"""Regression tests for 0-FN low-AF shadow mosaic detection and WT parent slippage controls."""

from __future__ import annotations

import random

import pytest

from muc_one_span.config import apply_mutation
from muc_one_span.hybrid.align import rc
from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
from muc_one_span.hybrid.slippage import verify_slippage_with_parents
from muc_one_span.hybrid.spans import ReadRecord, SpanRead, categorize_reads
from tests.unit.hybrid import synth
from tests.unit.hybrid import test_run_site_safety as rss
from tests.unit.hybrid.test_slippage import ANCH, UNIT, S, _rich_inner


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
    err: float = 0.005,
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


@pytest.mark.parametrize(
    ("case", "delta", "wt_n", "mos_n", "mut_name", "r_idx", "shape", "err", "parent_mode"),
    [
        ("wt_15pct_dupc", -1, 17, 3, "dupC", 5, None, 0.005, "wt"),
        ("wt_14pct_dupc", -1, 24, 4, "dupC", 5, None, 0.005, "wt"),
        ("c8_14pct_dupc", -1, 24, 4, "dupC", 5, None, 0.005, "c8"),
        ("wt_10pct_dupc_u1_ont_sat", -1, 54, 6, "dupC", 1, "ont_saturating_plus", 0.01, "wt"),
        ("wt_10pct_dupc_ont_asym", -1, 54, 6, "dupC", 5, "ont_asymmetric", 0.01, "wt"),
        ("c8_10pct_dupc", -1, 54, 6, "dupC", 5, None, 0.005, "c8"),
        ("wt_m2_10pct_dupc_ont_sat", -2, 54, 6, "dupC", 5, "ont_saturating_plus", 0.01, "wt"),
        ("c10_m2_10pct_dupc", -2, 54, 6, "dupC", 5, None, 0.005, "c10"),
        ("wt_10pct_dupa", -1, 54, 6, "dupA", 5, None, 0.005, "wt"),
        ("wt_10pct_delgccca", -1, 54, 6, "delGCCCA", 5, None, 0.005, "wt"),
        ("wt_10pct_insg", -1, 54, 6, "insG", 5, None, 0.005, "wt"),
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
) -> None:
    """0-FN: 10%-15% mosaics in WT, C10, and C8 polyclonal shadows stay gate-relevant."""
    base = _rich_inner(26)
    skip = None
    if parent_mode in ("c10", "c8"):
        mut_key = "insCCC_benign" if parent_mode == "c10" else "dupC"
        tok = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations[mut_key]["changes"])
        base, skip = [*base[:11], tok, *base[12:]], 11
    p_seq = synth.allele(base)
    mos_u = list(base[:delta])
    mos_u[r_idx] = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations[mut_name]["changes"])
    p_sp = _shaped_spans(p_seq, 400 if delta == -1 else 800, 1, shape, err)
    sh_sp = _poly_shadow(
        base, wt_n, 2, delta=delta, shape=shape, err=err, skip_idx=skip
    ) + _shaped_spans(synth.allele(mos_u), mos_n, 3, shape, err)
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
