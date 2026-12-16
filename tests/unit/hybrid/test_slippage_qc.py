"""Adversarial regression tests for hybrid/slippage_qc.py and ±1u flank-subclone safety."""

from __future__ import annotations

import random
from dataclasses import replace

import pytest

from muc_one_span.config import apply_mutation
from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
from muc_one_span.hybrid.polish import _runs
from muc_one_span.hybrid.slippage import recognise_slippage
from muc_one_span.hybrid.spans import Anchors, SpanRead, categorize_reads
from muc_one_span.settings import HybridSettings
from tests.unit.hybrid import synth
from tests.unit.hybrid.synth import LAYOUT

S = HybridSettings()
ANCH = Anchors.from_dictionary(synth.RD, S, LAYOUT)
UNIT = ANCH.unit_bp


def _rich_inner(n_units: int) -> list[str]:
    pattern = ["X", "X", "A", "X", "B", "X", "C", "X", "D", "X"]
    return [pattern[i % len(pattern)] for i in range(n_units)]


def _spans_from_seq(seq: str, n: int, seed: int, err: float = 0.015) -> list[SpanRead]:
    return categorize_reads(synth.reads(seq, n, err=err, seed=seed), ANCH, S).spanning


def test_absorbed_minus1u_ins25bp_and_smear_masked_dupc_flank_subclones_are_flagged() -> None:
    """Round 2 #1: -1u ins25bp (+25bp from -1u) and smear-masked -1u dupC must fail closed."""
    inner = _rich_inner(51)  # 60u total
    assert inner[20] == "X"
    parent_seq = synth.allele(inner)

    # (a) 15% -1u ins25bp (+25bp from -1u, inside 0.48u cap)
    u25 = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    u25[len(synth.PRE) + 20] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["ins25bp"]["changes"]
    )
    all25 = _spans_from_seq(parent_seq, 200, seed=130) + _spans_from_seq("".join(u25), 35, seed=131)
    m25 = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(all25), list(all25))],
        rejected=[],
        short_products=[],
        unassigned=[],
        total=len(all25),
    )
    recognise_slippage(m25, all25, S, UNIT, repeat_dict=synth.RD)
    assert any(r.get("flank_subclone") for r in m25.rejected) and m25.gate_relevant_rejections

    # (b) Non-gate "smear" entry at -1u must NOT silence the flank guard for -1u dupC.
    udup = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    udup[len(synth.PRE) + 20] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    alld = _spans_from_seq(parent_seq, 200, seed=132) + _spans_from_seq("".join(udup), 35, seed=133)
    md = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(alld), list(alld))],
        rejected=[
            {
                "center_bp": float(len(parent_seq) - UNIT),
                "units": 59,
                "support": 35,
                "reason": "smear",
            }
        ],
        short_products=[],
        unassigned=[],
        total=len(alld),
    )
    recognise_slippage(md, alld, S, UNIT, repeat_dict=synth.RD)
    assert any(r.get("flank_subclone") for r in md.rejected) and md.gate_relevant_rejections


@pytest.mark.parametrize(
    ("mut_name", "parent_unit", "inner_idx"),
    [
        ("insG", "X", 20),
        ("delinsAT", "X", 20),
        ("dupA", "X", 20),
        ("ins16bp", "C", 26),
        ("delGCCCA", "X", 20),
        ("del18_31", "X", 20),
        ("insC_pos23", "A", 22),
    ],
)
def test_random_unit_wt_slippage_mixed_with_minus1u_mosaic_is_flagged(
    mut_name: str, parent_unit: str, inner_idx: int
) -> None:
    """Round 2 #1: random-unit WT -1u slippage (col_hits > 2) must not hide non-dupC mosaics."""
    inner = _rich_inner(51)  # 60u total
    assert inner[inner_idx] == parent_unit
    parent_seq = synth.allele(inner)
    rng = random.Random(7)
    wt_slip = [
        _spans_from_seq(
            synth.allele(inner[: (d := rng.randrange(5, 45))] + inner[d + 1 :]), 1, seed=200 + i
        )[0]
        for i in range(42)
    ]
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    units[len(synth.PRE) + inner_idx] = apply_mutation(
        synth.RD.repeats[parent_unit], synth.RD.mutations[mut_name]["changes"]
    )
    mut_reads = _spans_from_seq("".join(units), 28, seed=300)
    all_spans = _spans_from_seq(parent_seq, 300, seed=301) + wt_slip + mut_reads
    model = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(all_spans), list(all_spans))],
        rejected=[],
        short_products=[],
        unassigned=[],
        total=len(all_spans),
    )
    recognise_slippage(model, all_spans, S, UNIT, repeat_dict=synth.RD)
    assert any(r.get("flank_subclone") for r in model.rejected), mut_name


def test_ont_stuttered_35pct_stacked_dupc_in_70_read_shadow_fails_closed() -> None:
    """Round 2 #2: realistic ONT + strand C8->C7 stutter in a 70-read shadow must still catch dupC."""
    inner = _rich_inner(26)  # 35u
    assert inner[11] == "X"
    parent_seq = synth.allele(inner)
    wt_m1 = synth.allele(inner[:-1])
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    units[len(synth.PRE) + 11] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    dupc_m1 = "".join(units)

    rng = random.Random(99)

    def _stutter_read(seq: str, strand: str, idx: int) -> SpanRead:
        out = []
        pos = 0
        for s, e, b in _runs(seq, 7):
            out.append(seq[pos:s])
            ln = e - s
            r = rng.random()
            if ln == 8:
                if (strand == "+" and r < 0.35) or (strand == "-" and r < 0.10):
                    ln = 7
            elif ln == 7:
                if strand == "+" and r < 0.25:
                    ln = 6
                elif r > 0.96:
                    ln = 8
            out.append(b * ln)
            pos = e
        out.append(seq[pos:])
        return SpanRead(f"sh_{idx}", "".join(out), 28.0, strand, 0, "motif")

    shadow_reads = [
        _stutter_read(dupc_m1 if i < 24 else wt_m1, "+" if i % 2 == 0 else "-", i)
        for i in range(70)
    ]
    parent_reads = _spans_from_seq(parent_seq, 400, seed=420)
    all_spans = parent_reads + shadow_reads
    model = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(parent_reads), list(parent_reads))],
        rejected=[
            {
                "center_bp": float(len(wt_m1)),
                "units": 34,
                "support": 70,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=list(shadow_reads),
        total=len(all_spans),
    )
    call = recognise_slippage(model, all_spans, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0 and model.gate_relevant_rejections


@pytest.mark.parametrize(
    ("mut_name", "n_mosaic"),
    [("dupC", 4), ("insG", 4), ("delinsAT", 4), ("insCCCC", 4), ("dupA", 3)],
)
def test_small_14_read_shadow_with_stacked_mosaic_fails_closed(
    mut_name: str, n_mosaic: int
) -> None:
    """Round 2 #2: small 14-read -1u shadows hiding 3-4 mosaic reads must never relabel pcr_slippage."""
    inner = _rich_inner(26)  # 35u
    assert inner[11] == "X"
    parent_seq = synth.allele(inner)
    wt_m1 = synth.allele(inner[:-1])
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    units[len(synth.PRE) + 11] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations[mut_name]["changes"]
    )
    shadow_reads = _spans_from_seq(wt_m1, 14 - n_mosaic, seed=410) + _spans_from_seq(
        "".join(units), n_mosaic, seed=411
    )
    parent_reads = _spans_from_seq(parent_seq, 250, seed=412)
    all_spans = parent_reads + shadow_reads
    model = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(parent_reads), list(parent_reads))],
        rejected=[
            {
                "center_bp": float(len(wt_m1)),
                "units": 34,
                "support": 14,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=list(shadow_reads),
        total=len(all_spans),
    )
    call = recognise_slippage(model, all_spans, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0 and model.gate_relevant_rejections


def test_shadow_cannot_drain_adjacent_accepted_peak_below_min_peak_reads() -> None:
    """Round 2 #4: shadow matched to peak65 must not drain neighboring peak63 below min_peak_reads."""
    inner65 = _rich_inner(56)  # 65u
    seq65, seq64, seq63 = (
        synth.allele(inner65),
        synth.allele(inner65[:-1]),
        synth.allele(inner65[:-2]),
    )
    p65_reads = [
        SpanRead(f"b{i}", seq65, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(40)
    ]
    s64_reads = [
        SpanRead(f"s{i}", seq64, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(10)
    ]
    p63_core = [
        SpanRead(f"a{i}", seq63, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(4)
    ]
    p63_members = p63_core + s64_reads  # 14 total; stripping s64 leaves 4 < min_peak_reads(8)
    model = LengthModel(
        peaks=[
            LengthPeak(float(len(seq63)), len(p63_members), list(p63_members)),
            LengthPeak(float(len(seq65)), len(p65_reads), list(p65_reads)),
        ],
        rejected=[
            {
                "center_bp": float(len(seq64)),
                "units": 64,
                "support": 10,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=[],
        total=len(p63_members) + len(p65_reads),
    )
    call = recognise_slippage(
        model,
        p63_members + p65_reads,
        replace(S, min_peak_reads=8, slippage_max_parent_frac_minus1=0.35),
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={1: [seq65]},
    )
    assert call.relabeled == 0
    assert model.peaks[0].support == 14
    assert model.gate_relevant_rejections
