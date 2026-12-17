"""Adversarial regression tests for hybrid/slippage_qc.py and ±1u flank-subclone safety."""

from __future__ import annotations

import random
from dataclasses import replace

import pytest

from muc_one_span.config import apply_mutation
from muc_one_span.hybrid.align import Columns, global_columns
from muc_one_span.hybrid.known_events import known_event_sites
from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
from muc_one_span.hybrid.polish import _runs
from muc_one_span.hybrid.slippage import recognise_slippage
from muc_one_span.hybrid.slippage_qc import _run_span_bounds, shadow_heterogeneity
from muc_one_span.hybrid.spans import Anchors, SpanRead, categorize_reads
from muc_one_span.settings import HybridSettings
from tests.unit.hybrid import run_minor_synth as rms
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


def _ont_stutter_read(
    seq: str,
    strand: str,
    idx: int,
    rng: random.Random,
    *,
    c7_del_plus: float = 0.25,
    c7_del_minus: float = 0.0,
    c8_del_plus: float = 0.35,
    c8_del_minus: float = 0.10,
) -> SpanRead:
    out = []
    pos = 0
    for s, e, b in _runs(seq, 7):
        out.append(seq[pos:s])
        ln = e - s
        r = rng.random()
        if ln == 8:
            if (strand == "+" and r < c8_del_plus) or (strand == "-" and r < c8_del_minus):
                ln = 7
        elif ln == 7:
            if (strand == "+" and r < c7_del_plus) or (strand == "-" and r < c7_del_minus):
                ln = 6
            elif r > 0.96:
                ln = 8
        out.append(b * ln)
        pos = e
    out.append(seq[pos:])
    return SpanRead(f"sh_{idx}", "".join(out), 28.0, strand, 0, "motif")


def _shadow_model(
    parent_seq: str,
    parent_reads: list[SpanRead],
    shadow_reads: list[SpanRead],
    shadow_bp: int,
    shadow_units: int,
) -> LengthModel:
    return LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(parent_reads), list(parent_reads))],
        rejected=[
            {
                "center_bp": float(shadow_bp),
                "units": shadow_units,
                "support": len(shadow_reads),
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=list(shadow_reads),
        total=len(parent_reads) + len(shadow_reads),
    )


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
    shadow_reads = [
        _ont_stutter_read(dupc_m1 if i < 24 else wt_m1, "+" if i % 2 == 0 else "-", i, rng)
        for i in range(70)
    ]
    parent_reads = _spans_from_seq(parent_seq, 400, seed=420)
    model = _shadow_model(parent_seq, parent_reads, shadow_reads, len(wt_m1), 34)
    call = recognise_slippage(model, parent_reads + shadow_reads, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0 and model.gate_relevant_rejections


def test_round3_stacked_inscccc_and_low_af_dupc_shadows_fail_closed() -> None:
    """Round 3 #1: 40% insCCCC (n=70), 26% HiFi dupC (n=35), and 25.7% ONT dupC (n=70) fail closed."""
    inner = _rich_inner(26)  # 35u
    assert inner[11] == "X"
    parent_seq = synth.allele(inner)
    wt_m1 = synth.allele(inner[:-1])
    parent_reads = _spans_from_seq(parent_seq, 400, seed=520)

    def _mut_m1(mut_name: str) -> str:
        units = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
        units[len(synth.PRE) + 11] = apply_mutation(
            synth.RD.repeats["X"], synth.RD.mutations[mut_name]["changes"]
        )
        return "".join(units)

    # (a) 40% (28/70) stacked insCCCC (C7->C11, |delta|=4 > phase_run_bg_window=3) at n=70.
    ins4_reads = _spans_from_seq(wt_m1, 42, seed=521, err=0.01) + _spans_from_seq(
        _mut_m1("insCCCC"), 28, seed=522, err=0.01
    )
    m_ins4 = _shadow_model(parent_seq, parent_reads, ins4_reads, len(wt_m1), 34)
    c_ins4 = recognise_slippage(
        m_ins4,
        parent_reads + ins4_reads,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
    )
    assert c_ins4.relabeled == 0 and m_ins4.gate_relevant_rejections

    # (b) 26% (9/35) HiFi stacked dupC in a 35-read shadow.
    dupc_m1 = _mut_m1("dupC")
    hifi_reads = _spans_from_seq(wt_m1, 26, seed=523, err=0.015) + _spans_from_seq(
        dupc_m1, 9, seed=524, err=0.015
    )
    m_hifi = _shadow_model(parent_seq, parent_reads, hifi_reads, len(wt_m1), 34)
    c_hifi = recognise_slippage(
        m_hifi,
        parent_reads + hifi_reads,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
    )
    assert c_hifi.relabeled == 0 and m_hifi.gate_relevant_rejections

    # (c) 25.7% (18/70) ONT-stuttered stacked dupC in a 70-read shadow.
    rng = random.Random(525)
    ont_reads = [
        _ont_stutter_read(dupc_m1 if i < 18 else wt_m1, "+" if i % 2 == 0 else "-", i, rng)
        for i in range(70)
    ]
    m_ont = _shadow_model(parent_seq, parent_reads, ont_reads, len(wt_m1), 34)
    c_ont = recognise_slippage(
        m_ont,
        parent_reads + ont_reads,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
    )
    assert c_ont.relabeled == 0 and m_ont.gate_relevant_rejections


def test_round3_wt_ont_and_hifi_70_read_shadows_pass_cleanly() -> None:
    """Round 3 #1: relaxing shadow alpha=0.05 and always checking clean peers must not FP on WT n=70."""
    inner = _rich_inner(26)  # 35u
    parent_seq = synth.allele(inner)
    wt_m1 = synth.allele(inner[:-1])
    parent_reads = _spans_from_seq(parent_seq, 400, seed=530)

    # Pure WT HiFi 70-read shadow.
    hifi_wt = _spans_from_seq(wt_m1, 70, seed=531, err=0.015)
    m_hifi = _shadow_model(parent_seq, parent_reads, hifi_wt, len(wt_m1), 34)
    c_hifi = recognise_slippage(
        m_hifi,
        parent_reads + hifi_wt,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
    )
    assert c_hifi.relabeled == 1 and not m_hifi.gate_relevant_rejections

    # Pure WT ONT-stuttered 70-read shadow.
    rng = random.Random(532)
    ont_wt = [
        _ont_stutter_read(wt_m1, "+" if i % 2 == 0 else "-", i, rng, c7_del_minus=0.05)
        for i in range(70)
    ]
    m_ont = _shadow_model(parent_seq, parent_reads, ont_wt, len(wt_m1), 34)
    c_ont = recognise_slippage(
        m_ont,
        parent_reads + ont_wt,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
    )
    assert c_ont.relabeled == 1 and not m_ont.gate_relevant_rejections

    # Round 4 #1: realistic all-length ONT stutter (G4@178, C4, C6, C7) on WT and benign C10 n=60.
    rng_r4 = random.Random(801)
    rms_wt = categorize_reads(
        [rms.read(wt_m1, "ont", rng_r4, f"wt60_{i}") for i in range(60)], ANCH, S
    ).spanning
    m_r4_wt = _shadow_model(parent_seq, parent_reads, rms_wt, len(wt_m1), 34)
    c_r4_wt = recognise_slippage(
        m_r4_wt,
        parent_reads + rms_wt,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
    )
    assert c_r4_wt.relabeled == 1 and not m_r4_wt.gate_relevant_rejections

    c10_unit = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations["insCCC_benign"]["changes"])
    inner_c10 = [*inner[:11], c10_unit, *inner[12:]]
    pseq_c10 = synth.allele(inner_c10)
    m1_c10 = synth.allele(inner_c10[:-1])
    pr_c10 = _spans_from_seq(pseq_c10, 400, seed=533)
    rng_c10 = random.Random(801)
    rms_c10 = categorize_reads(
        [rms.read(m1_c10, "ont", rng_c10, f"c10_{i}") for i in range(60)], ANCH, S
    ).spanning
    m_c10 = _shadow_model(pseq_c10, pr_c10, rms_c10, len(m1_c10), 34)
    c_c10 = recognise_slippage(
        m_c10,
        pr_c10 + rms_c10,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [pseq_c10]},
    )
    assert c_c10.relabeled == 1 and not m_c10.gate_relevant_rejections


def test_round3_small_shifted_flank_insg_and_stuttered_del18_31_fail_closed() -> None:
    """Round 3 #2: 4/14 shifted flank insG and skewed ONT C7->C6 del18_31 must both fail closed."""
    inner = _rich_inner(51)  # 60u total
    assert inner[20] == "X"
    parent_seq = synth.allele(inner)

    # (a) 4/14 (29%) small shifted flank band: 10 random-unit WT -1u slippage + 4 -1u insG reads.
    rng_a = random.Random(601)
    wt_small = [
        _spans_from_seq(
            synth.allele(inner[: (d := rng_a.randrange(5, 45))] + inner[d + 1 :]),
            1,
            seed=610 + i,
        )[0]
        for i in range(10)
    ]
    u_insg = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    u_insg[len(synth.PRE) + 20] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["insG"]["changes"]
    )
    insg_reads = _spans_from_seq("".join(u_insg), 4, seed=620)
    parent_small = _spans_from_seq(parent_seq, 200, seed=621)
    all_a = parent_small + wt_small + insg_reads
    m_a = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(all_a), list(all_a))],
        rejected=[],
        short_products=[],
        unassigned=[],
        total=len(all_a),
    )
    recognise_slippage(
        m_a, all_a, S, UNIT, repeat_dict=synth.RD, parent_consensuses={0: [parent_seq]}
    )
    assert any(r.get("flank_subclone") for r in m_a.rejected) and m_a.gate_relevant_rejections

    # (b) Skewed ONT + C7->C6 stutter (65% + / 15% -, 80/20 strand skew) collapses del18_31
    # raw carrier unit median from 46 -> 45 (0 mod 3), while non-carriers shift toward 59 (delta=-14).
    wt_m1 = synth.allele(inner[:-1])
    rng_b = random.Random(630)
    u_del = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    u_del[len(synth.PRE) + 20] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["del18_31"]["changes"]
    )
    del_seq = "".join(u_del)
    wt_stut = [
        _ont_stutter_read(
            synth.allele(inner[: (d := rng_b.randrange(5, 45))] + inner[d + 1 :]),
            "+" if i % 5 != 0 else "-",
            i,
            rng_b,
            c7_del_plus=0.65,
            c7_del_minus=0.15,
        )
        for i in range(42)
    ]
    del_stut = [
        _ont_stutter_read(
            del_seq,
            "+" if i % 5 != 0 else "-",
            100 + i,
            rng_b,
            c7_del_plus=0.65,
            c7_del_minus=0.15,
        )
        for i in range(28)
    ]
    known = known_event_sites(synth.RD, S)
    rseqs = set(synth.RD.repeats.values())
    het_wt = shadow_heterogeneity(
        wt_m1, wt_stut, S, UNIT, known=known, repeat_seqs=rseqs, allow_col_snps=True
    )
    assert het_wt.col_hits > 2 and not het_wt.flagged
    het_del = shadow_heterogeneity(
        wt_m1, wt_stut + del_stut, S, UNIT, known=known, repeat_seqs=rseqs, allow_col_snps=True
    )
    assert het_del.col_hits > 2 and het_del.flagged


def test_round4_wt_ont_saturating_shifted_flank_and_clean_excess_coverage() -> None:
    """Round 4 #2/#3: pure WT ont_saturating shifted flank stays clean; shifted dupC/insCCCC fail closed."""
    inner = _rich_inner(51)  # 60u total
    parent_seq = synth.allele(inner)
    wt_m1 = synth.allele(inner[:-1])
    known = known_event_sites(synth.RD, S)
    rseqs = set(synth.RD.repeats.values())

    # (a) Pure WT ont_saturating shifted -1u flank band (n=50) must NOT false-flag E2E.
    rng_sat = random.Random(2000)
    flank_sat = categorize_reads(
        [
            rms.read(
                synth.allele(inner[: (d := rng_sat.randrange(5, 45))] + inner[d + 1 :]),
                "ont_saturating",
                rng_sat,
                f"sat_{i}",
            )
            for i in range(50)
        ],
        ANCH,
        S,
    ).spanning
    p_reads = _spans_from_seq(parent_seq, 400, seed=900)
    all_sat = p_reads + flank_sat
    m_sat = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), len(all_sat), list(all_sat))],
        rejected=[],
        short_products=[],
        unassigned=[],
        total=len(all_sat),
    )
    recognise_slippage(
        m_sat, all_sat, S, UNIT, repeat_dict=synth.RD, parent_consensuses={0: [parent_seq]}
    )
    assert not any(r.get("flank_subclone") for r in m_sat.rejected)

    # (b) 4/14 small shifted flank dupC exercises _shifted_band_frameshift_hit's _clean_run_excess path.
    rng_s = random.Random(4000)
    wt_10 = [
        _spans_from_seq(
            synth.allele(inner[: (d := rng_s.randrange(5, 45))] + inner[d + 1 :]),
            1,
            seed=4100 + i,
        )[0]
        for i in range(10)
    ]
    u_dup = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    u_dup[len(synth.PRE) + 20] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    dup_seq = "".join(u_dup)
    het_4_14 = shadow_heterogeneity(
        wt_m1,
        wt_10 + _spans_from_seq(dup_seq, 4, seed=4500),
        S,
        UNIT,
        known=known,
        repeat_seqs=rseqs,
        allow_col_snps=True,
    )
    assert het_4_14.col_hits > 2 and het_4_14.flagged

    # (c) Skewed ONT shifted dupC at n=70 (>=25) exercises the strand-aware/strong-ratio branch too.
    rng_d = random.Random(3005)
    wt_42 = [
        _ont_stutter_read(
            synth.allele(inner[: (d := rng_d.randrange(5, 45))] + inner[d + 1 :]),
            "+" if i % 5 != 0 else "-",
            i,
            rng_d,
            c7_del_plus=0.65,
            c7_del_minus=0.15,
        )
        for i in range(42)
    ]
    dup_28 = [
        _ont_stutter_read(
            dup_seq,
            "+" if i % 5 != 0 else "-",
            100 + i,
            rng_d,
            c7_del_plus=0.65,
            c7_del_minus=0.15,
        )
        for i in range(28)
    ]
    het_70 = shadow_heterogeneity(
        wt_m1, wt_42 + dup_28, S, UNIT, known=known, repeat_seqs=rseqs, allow_col_snps=True
    )
    assert het_70.col_hits > 2 and het_70.flagged


def test_round4_run_span_bounds_trims_adjacent_run_stutter_and_keeps_left_edge_inserts() -> None:
    """Round 4 #3: _run_span_bounds trims adjacent C4/G3 boundary stutter while keeping ins[st] inserts."""

    def _span_len(*args: object, **kwargs: object) -> int:
        left, right = _run_span_bounds(*args, **kwargs)  # type: ignore[arg-type]
        return right - left

    # C4->C5 stutter placed at ins[6] right before adjacent G3 ([6, 9)): trimmed to 3 with left_run_base="C".
    p_c5 = global_columns("AGCCCCCGGGCT", "AGCCCCGGGCT")
    assert _span_len(p_c5, 6, 9) == 4
    assert _span_len(p_c5, 6, 9, left_run_base="C") == 3

    # G3->G4 stutter placed at ins[6] right after adjacent C4 ([2, 6)): trimmed to 4 with right_run_base="G".
    p_g4 = Columns(
        cols=list("AGCCCCGGGCT"),
        ins={6: "G"},
        t2q=[0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12],
        first=0,
        last=11,
    )
    assert _span_len(p_g4, 2, 6) == 5
    assert _span_len(p_g4, 2, 6, right_run_base="G") == 4

    # Non-run left-edge insertion (insG_pos54 shape: CGCG|CCC|GC -> CGCGG|CCC|GC): captured as +1 (len 4).
    p_ins = global_columns("ACGCGGCCCGC", "ACGCGCCCGC")
    assert _span_len(p_ins, 5, 8) == 4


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
    model = _shadow_model(parent_seq, parent_reads, shadow_reads, len(wt_m1), 34)
    call = recognise_slippage(model, parent_reads + shadow_reads, S, UNIT, repeat_dict=synth.RD)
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
