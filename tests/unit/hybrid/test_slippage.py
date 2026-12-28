"""Tests for fail-closed, structurally verified whole-unit PCR slippage recognition."""

from __future__ import annotations

from dataclasses import replace

import pytest

from muc_one_span.config import apply_mutation
from muc_one_span.hybrid.lengths import GATE_RELEVANT_REJECTIONS, fit_length_model
from muc_one_span.hybrid.slippage import SLIPPAGE_REASON, recognise_slippage
from muc_one_span.hybrid.spans import Anchors, SpanRead, categorize_reads
from muc_one_span.settings import HybridSettings
from tests.unit.hybrid import synth
from tests.unit.hybrid.synth import LAYOUT

S = HybridSettings()
ANCH = Anchors.from_dictionary(synth.RD, S, LAYOUT)
UNIT = ANCH.unit_bp
ERR = 0.015


def _spans_from_seq(seq: str, n: int, seed: int, **kw: float) -> list[SpanRead]:
    reads = synth.reads(seq, n, err=ERR, seed=seed, **kw)
    return categorize_reads(reads, ANCH, S).spanning


def _rich_inner(length: int) -> list[str]:
    """Realistic varied repeat composition (not all identical X)."""
    pattern = ["X", "X", "A", "X", "B", "X", "C", "X", "D", "X"]
    return [pattern[i % len(pattern)] for i in range(length)]


def _long_allele() -> str:
    return synth.allele(_rich_inner(56))  # 65u second diploid allele


def test_prjeb92208_like_minus1_minus2_plus1_slippage_normals_resolve() -> None:
    """Diploid normal (25u/65u) with -1u, -2u, and +1u PCR slippage resolves all three."""
    short_inner = _rich_inner(16)  # 25u total (5 pre + 16 + 4 after)
    a1 = synth.allele(short_inner)
    a1_m1 = synth.allele(short_inner[:-1])  # -1u contraction
    a1_m2 = synth.allele(short_inner[:-2])  # -2u contraction
    a1_p1 = synth.allele([*short_inner, "X"])  # +1u expansion
    a2 = _long_allele()

    reads = (
        _spans_from_seq(a1, 400, seed=1)
        + _spans_from_seq(a1_m1, 60, seed=2)  # 15.0% of a1 (<= 25%)
        + _spans_from_seq(a1_m2, 16, seed=3)  # 4.0% of a1 (<= 8%, <= -1u)
        + _spans_from_seq(a1_p1, 16, seed=5)  # 4.0% of a1 (<= 5%)
        + _spans_from_seq(a2, 300, seed=4)
    )
    # Without slippage recognition, all three shadow peaks are gate-relevant -> INCONCLUSIVE.
    before = fit_length_model(reads, S, ANCH)
    assert len(before.peaks) == 2
    assert len(before.gate_relevant_rejections) == 3

    model = fit_length_model(reads, S, ANCH)
    call = recognise_slippage(model, reads, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 3
    assert model.gate_relevant_rejections == []
    slip_entries = [r for r in model.rejected if r["reason"] == SLIPPAGE_REASON]
    assert {r["delta_units"] for r in slip_entries} == {-2, -1, 1}
    assert all(r["excess_edits"] == 0 for r in slip_entries)
    # Shadow reads are recorded in slippage_products and excluded from parent members/unassigned.
    slip_names = {s.name for s in model.slippage_products}
    assert slip_names
    member_names = {m.name for p in model.peaks for m in p.members}
    unassigned_names = {u.name for u in model.unassigned}
    assert slip_names.isdisjoint(member_names)
    assert slip_names.isdisjoint(unassigned_names)


def test_slippage_recognition_can_be_switched_off() -> None:
    inner = _rich_inner(26)  # 35u total
    reads = (
        _spans_from_seq(synth.allele(inner), 400, seed=10)
        + _spans_from_seq(synth.allele(inner[:-1]), 60, seed=11)
        + _spans_from_seq(_long_allele(), 300, seed=12)
    )
    off = replace(S, slippage_recognition=False)
    model = fit_length_model(reads, off, ANCH)
    call = recognise_slippage(model, reads, off, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0
    assert model.slippage_products == []
    assert [r["reason"] for r in model.gate_relevant_rejections] == ["support_below_threshold"]


@pytest.mark.parametrize(
    ("mut_name", "parent_unit", "unit_drop"),
    [
        ("dupC", "X", 1),
        ("insG", "X", 1),
        ("dupA", "C", 1),
        ("delGCCCA", "X", 1),
        ("ins16bp", "C", 2),
    ],
)
def test_minor_pathogenic_allele_at_slippage_offset_is_never_dismissed(
    mut_name: str, parent_unit: str, unit_drop: int
) -> None:
    """15% minor pathogenic allele at -1u/-2u length MUST stay gate-relevant (0 false NEGATIVEs)."""
    inner = _rich_inner(16)  # 25u total
    parent_seq = synth.allele(inner)
    mut_inner = list(inner[:-unit_drop])
    # Place parent_unit at index 8 and apply pathogenic mutation there.
    mut_inner[8] = parent_unit
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *mut_inner, *synth.POST]]
    target_idx = len(synth.PRE) + 8
    units[target_idx] = apply_mutation(
        synth.RD.repeats[parent_unit], synth.RD.mutations[mut_name]["changes"]
    )
    minor_pathogenic_seq = "".join(units)

    reads = (
        _spans_from_seq(parent_seq, 400, seed=20)
        + _spans_from_seq(minor_pathogenic_seq, 60 if unit_drop == 1 else 20, seed=21)
        + _spans_from_seq(_long_allele(), 300, seed=22)
    )
    model = fit_length_model(reads, S, ANCH)
    assert model.gate_relevant_rejections, (
        "precondition: minor pathogenic peak must appear rejected"
    )
    call = recognise_slippage(model, reads, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0, (mut_name, model.rejected)
    assert model.slippage_products == []
    assert any(r["reason"] in GATE_RELEVANT_REJECTIONS for r in model.rejected)


def test_mosaic_dupc_20_to_40_percent_at_minus1u_never_dismissed() -> None:
    """15-40% pathogenic dupC mosaic at -1u length is never dismissed as slippage."""
    inner = _rich_inner(26)  # 35u total
    parent_seq = synth.allele(inner)
    mut_inner = list(inner[:-1])
    mut_inner[12] = "X"
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *mut_inner, *synth.POST]]
    units[len(synth.PRE) + 12] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    mosaic_seq = "".join(units)

    for mosaic_n in (60, 80, 100, 160):  # 15%, 20%, 25%, 40% of 400-read parent
        reads = (
            _spans_from_seq(parent_seq, 400, seed=30)
            + _spans_from_seq(mosaic_seq, mosaic_n, seed=31)
            + _spans_from_seq(_long_allele(), 300, seed=32)
        )
        model = fit_length_model(reads, S, ANCH)
        call = recognise_slippage(model, reads, S, UNIT, repeat_dict=synth.RD)
        assert call.relabeled == 0, (mosaic_n, model.rejected)
        assert bool(model.gate_relevant_rejections)


@pytest.mark.parametrize(
    ("mut_name", "inner_idx", "parent_unit", "mosaic_frac"),
    [
        ("dupC", 11, "X", 0.40),
        ("dupC", 11, "X", 0.25),
        ("insG", 11, "X", 0.40),
        ("insG", 11, "X", 0.25),
        ("delinsAT", 11, "X", 0.40),
        ("delinsAT", 11, "X", 0.25),
        ("dupA", 11, "X", 0.40),
        ("dupA", 11, "X", 0.25),
        ("dupA", 16, "C", 0.40),
        ("ins16bp", 16, "C", 0.25),
    ],
)
def test_stacked_same_backbone_mosaic_inside_wt_minus1u_slippage_fails_closed(
    mut_name: str, inner_idx: int, parent_unit: str, mosaic_frac: float
) -> None:
    """25-40% same-backbone pathogenic mosaics hiding inside WT -1u slippage MUST fail closed."""
    inner = _rich_inner(26)  # 35u total
    assert inner[inner_idx] == parent_unit  # same backbone: zero phantom repeat-type SNPs
    parent_seq = synth.allele(inner)
    wt_m1_seq = synth.allele(inner[:-1])
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    units[len(synth.PRE) + inner_idx] = apply_mutation(
        synth.RD.repeats[parent_unit], synth.RD.mutations[mut_name]["changes"]
    )
    mosaic_m1_seq = "".join(units)

    shadow_n = 70
    mosaic_n = round(shadow_n * mosaic_frac)
    wt_n = shadow_n - mosaic_n
    reads = (
        _spans_from_seq(parent_seq, 400, seed=40)
        + _spans_from_seq(wt_m1_seq, wt_n, seed=41)
        + _spans_from_seq(mosaic_m1_seq, mosaic_n, seed=42)
        + _spans_from_seq(_long_allele(), 300, seed=43)
    )
    model = fit_length_model(reads, S, ANCH)
    assert model.gate_relevant_rejections, "precondition: -1u peak must appear as rejected"
    call = recognise_slippage(model, reads, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0, (mut_name, mosaic_frac, model.rejected)
    assert bool(model.gate_relevant_rejections)


def test_distinct_wt_haplotype_at_minus1u_is_not_slippage() -> None:
    """A genuine minor WT allele with different repeat composition at -1u fails excess_edits."""
    parent_inner = ["X"] * 26  # 35u total
    # Distinct haplotype differing at 6 interior repeat units (6 SNPs, exact -1u length).
    distinct_inner = ["X"] * 8 + ["A", "B", "C", "D", "E", "H"] + ["X"] * 11
    reads = (
        _spans_from_seq(synth.allele(parent_inner), 400, seed=50)
        + _spans_from_seq(synth.allele(distinct_inner), 60, seed=51)
        + _spans_from_seq(_long_allele(), 300, seed=52)
    )
    model = fit_length_model(reads, S, ANCH)
    assert model.gate_relevant_rejections, "precondition: -1u peak must appear as rejected"
    call = recognise_slippage(model, reads, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0
    assert [r["reason"] for r in model.gate_relevant_rejections] == ["support_below_threshold"]


def test_non_monotonic_minus2u_peak_without_minus1u_is_not_slippage() -> None:
    """A -2u cluster stronger than the -1u band violates monotonicity and stays gate-relevant."""
    inner = _rich_inner(26)  # 35u total
    reads = (
        _spans_from_seq(synth.allele(inner), 400, seed=60)
        + _spans_from_seq(synth.allele(inner[:-2]), 18, seed=61)
        + _spans_from_seq(_long_allele(), 300, seed=62)
    )  # 4.5% of parent at -2u, 0 reads at -1u -> NOT monotonic PCR slippage!
    model = fit_length_model(reads, S, ANCH)
    assert model.gate_relevant_rejections, "precondition: -2u peak must appear as rejected"
    call = recognise_slippage(model, reads, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0
    assert [r["reason"] for r in model.gate_relevant_rejections] == ["support_below_threshold"]


def test_slippage_above_parent_fraction_cap_stays_gate_relevant() -> None:
    inner = _rich_inner(26)  # 35u total
    reads = (
        _spans_from_seq(synth.allele(inner), 400, seed=70)
        + _spans_from_seq(synth.allele(inner[:-1]), 60, seed=71)
        + _spans_from_seq(_long_allele(), 300, seed=72)
    )
    strict = replace(S, slippage_max_parent_frac_minus1=0.05, slippage_max_parent_frac_minus2=0.04)
    model = fit_length_model(reads, strict, ANCH)
    assert model.gate_relevant_rejections, "precondition: -1u peak must appear as rejected"
    call = recognise_slippage(model, reads, strict, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0
    assert [r["reason"] for r in model.gate_relevant_rejections] == ["support_below_threshold"]


def test_pathogenic_parent_with_own_minus1u_slippage_recognised() -> None:
    """If the accepted parent carries dupC, its own -1u dupC slippage copy is verified slippage."""
    inner = _rich_inner(26)  # 35u total
    inner[12] = "X"
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *inner, *synth.POST]]
    units[len(synth.PRE) + 12] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    parent_dupc = "".join(units)
    # Delete last internal repeat (still carries the exact same dupC at index 12).
    slip_dupc = "".join([*units[: len(synth.PRE) + 25], *units[len(synth.PRE) + 26 :]])

    reads = (
        _spans_from_seq(parent_dupc, 400, seed=80)
        + _spans_from_seq(slip_dupc, 60, seed=81)
        + _spans_from_seq(_long_allele(), 300, seed=82)
    )
    model = fit_length_model(reads, S, ANCH)
    assert model.gate_relevant_rejections, "precondition: -1u dupC shadow must appear as rejected"
    call = recognise_slippage(model, reads, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 1
    assert model.gate_relevant_rejections == []


def _write_fastq(path, records) -> None:
    lines = []
    for rec in records:
        lines.append(f"@{rec.name}\n{rec.seq}\n+\n{rec.qual}\n")
    path.write_text("".join(lines))


def test_engine_resolves_diploid_normal_with_slippage_and_keeps_shadows_out(tmp_path) -> None:
    """End-to-end engine.py: verified -1u/-2u slippage resolves to NEGATIVE with shadow reads excluded."""
    from muc_one_span.classify import classify_sequence
    from muc_one_span.hybrid.engine import annotate_read_support, reconstruct_alleles
    from muc_one_span.report import compute_clinical_decision
    from muc_one_span.settings import DEFAULT_SETTINGS

    short_inner = _rich_inner(16)  # 25u
    a1 = synth.allele(short_inner)
    a1_m1 = synth.allele(short_inner[:-1])
    a1_m2 = synth.allele(short_inner[:-2])
    a2 = _long_allele()

    r_a1 = synth.reads(a1, 200, err=ERR, seed=91)
    r_m1 = synth.reads(a1_m1, 30, err=ERR, seed=92)
    r_m2 = synth.reads(a1_m2, 8, err=ERR, seed=93)
    r_a2 = synth.reads(a2, 150, err=ERR, seed=94)
    fq = tmp_path / "slippage_normal.fastq"
    _write_fastq(fq, r_a1 + r_m1 + r_m2 + r_a2)

    res = reconstruct_alleles(fq, tmp_path, synth.RD, DEFAULT_SETTINGS)
    assert res.block["slippage_product_reads"] >= 30
    assert res.block["slippage_product_fraction"] > 0
    assert res.block["selection_status"] == "resolved"
    assert any(r["reason"] == SLIPPAGE_REASON for r in res.block["rejected_peaks"])

    # Shadow reads must NOT contaminate parent consensus members or read_names.
    shadow_names = {r.name for r in r_m1 + r_m2}
    parent_names = set(res.read_names["allele_1"]) | set(res.read_names["allele_2"])
    assert shadow_names.isdisjoint(parent_names)

    classifications = {}
    for k, fa in res.consensus_paths.items():
        seq = "".join(line for line in fa.read_text().splitlines() if not line.startswith(">"))
        cls = classify_sequence(seq, synth.RD)
        cls = annotate_read_support(k, seq, cls, rd=synth.RD, members=res.members, settings=S)
        classifications[k] = {
            "structure": cls["structure"],
            "mutations": cls["mutations_detected"],
            "ambiguous_bases": cls["ambiguous_bases"],
            "muc1_fs": cls["muc1_fs"],
        }
    summary = {
        "run_status": {"status": "completed"},
        "alleles": res.alleles,
        "classifications": classifications,
        "hybrid": res.block,
    }
    assert compute_clinical_decision(summary)["state"] == "NO_PATHOGENIC_VARIANT_DETECTED"


def test_engine_never_dismisses_20pct_mosaic_pathogenic_minus1u_control(tmp_path) -> None:
    """End-to-end engine.py: 20% dupC mosaic at -1u MUST NOT be dismissed as slippage or NEGATIVE."""
    from muc_one_span.classify import classify_sequence
    from muc_one_span.hybrid.engine import annotate_read_support, reconstruct_alleles
    from muc_one_span.report import compute_clinical_decision
    from muc_one_span.settings import DEFAULT_SETTINGS

    inner = _rich_inner(26)  # 35u
    parent_seq = synth.allele(inner)
    mut_inner = list(inner[:-1])
    mut_inner[12] = "X"
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *mut_inner, *synth.POST]]
    units[len(synth.PRE) + 12] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    mosaic_dupc_seq = "".join(units)

    fq = tmp_path / "mosaic_20pct_dupc.fastq"
    _write_fastq(
        fq,
        synth.reads(parent_seq, 250, err=ERR, seed=101)
        + synth.reads(mosaic_dupc_seq, 50, err=ERR, seed=102)  # 20% of 250-read parent
        + synth.reads(_long_allele(), 200, err=ERR, seed=103),
    )

    res = reconstruct_alleles(fq, tmp_path, synth.RD, DEFAULT_SETTINGS)
    assert res.block["slippage_product_reads"] == 0
    assert res.block["selection_status"] != "resolved"
    assert not any(r["reason"] == SLIPPAGE_REASON for r in res.block["rejected_peaks"])

    classifications = {}
    for k, fa in res.consensus_paths.items():
        seq = "".join(line for line in fa.read_text().splitlines() if not line.startswith(">"))
        cls = classify_sequence(seq, synth.RD)
        cls = annotate_read_support(k, seq, cls, rd=synth.RD, members=res.members, settings=S)
        classifications[k] = {
            "structure": cls["structure"],
            "mutations": cls["mutations_detected"],
            "ambiguous_bases": cls["ambiguous_bases"],
            "muc1_fs": cls["muc1_fs"],
        }
    summary = {
        "run_status": {"status": "completed"},
        "alleles": res.alleles,
        "classifications": classifications,
        "hybrid": res.block,
    }
    decision = compute_clinical_decision(summary)
    assert decision["state"] != "NO_PATHOGENIC_VARIANT_DETECTED"


def test_combined_minus1_and_plus1_shadows_cannot_jointly_drain_parent_below_min_peak_reads() -> (
    None
):
    """Two verified shadows (-1u and +1u) must not jointly drain parent.support < min_peak_reads."""
    from muc_one_span.hybrid.lengths import LengthModel, LengthPeak

    inner = _rich_inner(16)  # 25u
    parent_seq = synth.allele(inner)
    m1_seq = synth.allele(inner[:-1])
    p1_seq = synth.allele([*inner, "X"])

    core_parent = [
        SpanRead(f"p{i}", parent_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif")
        for i in range(5)
    ]
    m1_reads = [
        SpanRead(f"m{i}", m1_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(4)
    ]
    p1_reads = [
        SpanRead(f"u{i}", p1_seq, 30.0, "+" if i % 2 == 0 else "-", 0, "motif") for i in range(4)
    ]
    all_members = core_parent + m1_reads + p1_reads  # 13 total (5 core + 4 -1u + 4 +1u)
    peak = LengthPeak(
        center_bp=float(len(parent_seq)), support=len(all_members), members=list(all_members)
    )
    model = LengthModel(
        peaks=[peak],
        rejected=[
            {
                "center_bp": float(len(m1_seq)),
                "units": 24,
                "support": 4,
                "reason": "support_below_threshold",
            },
            {
                "center_bp": float(len(p1_seq)),
                "units": 26,
                "support": 4,
                "reason": "support_below_threshold",
            },
        ],
        short_products=[],
        unassigned=[],
        total=len(all_members),
    )
    lax = replace(
        S,
        min_peak_reads=8,
        slippage_max_parent_frac_minus1=0.45,
        slippage_max_parent_frac_plus1=0.45,
    )
    call = recognise_slippage(
        model, all_members, lax, UNIT, repeat_dict=synth.RD, parent_consensuses={0: [parent_seq]}
    )
    # Only the first shadow (-1u) can verify (13 - 4 = 9 >= 8); +1u would drop to 5 < 8.
    assert call.relabeled == 1
    assert model.peaks[0].support >= lax.min_peak_reads
    assert len(model.gate_relevant_rejections) == 1


def test_absorbed_minus1u_dupc_subclone_without_rejected_peak_is_flagged() -> None:
    """F1 guard: a 15% -1u dupC subclone smoothed into parent flank (0 rejected peaks) fails closed."""
    from muc_one_span.hybrid.lengths import LengthModel, LengthPeak

    inner = _rich_inner(36)  # 45u
    assert inner[11] == "X"
    parent_seq = synth.allele(inner)
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    units[len(synth.PRE) + 11] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    mosaic_m1 = "".join(units)

    parent_reads = _spans_from_seq(parent_seq, 200, seed=120)
    mosaic_reads = _spans_from_seq(mosaic_m1, 35, seed=121)  # 17.5% of parent at -1u
    all_spans = parent_reads + mosaic_reads
    # Simulate KDE smoothing the -1u cluster into the parent peak (zero rejected peaks).
    model = LengthModel(
        peaks=[
            LengthPeak(
                center_bp=float(len(parent_seq)), support=len(all_spans), members=list(all_spans)
            )
        ],
        rejected=[],
        short_products=[],
        unassigned=[],
        total=len(all_spans),
    )
    call = recognise_slippage(model, all_spans, S, UNIT, repeat_dict=synth.RD)
    assert call.relabeled == 0
    flanks = [r for r in model.rejected if r.get("flank_subclone")]
    assert len(flanks) == 1
    assert flanks[0]["reason"] == "support_below_threshold"
    assert flanks[0]["plus_reads"] > 0 and flanks[0]["minus_reads"] > 0
    assert flanks[0]["parent_support"] == len(all_spans)
    assert bool(model.gate_relevant_rejections)


def _poly_reads(
    inner: list[str],
    n: int,
    seed: int,
    *,
    delta: int = -1,
    skip_idx: int | None = None,
    shape: str | None = None,
) -> list[SpanRead]:
    import random

    from muc_one_span.hybrid.align import rc
    from muc_one_span.hybrid.spans import ReadRecord
    from tests.unit.hybrid import test_run_site_safety as rss

    rng = random.Random(seed)
    out: list[SpanRead] = []
    choices = [j for j in range(len(inner)) if j != skip_idx]
    for i in range(n):
        drop = set(rng.sample(choices, abs(delta)))
        seq = synth.allele([u for k, u in enumerate(inner) if k not in drop])
        if shape is None:
            out.extend(_spans_from_seq(seq, 1, seed * 1000 + i))
        else:
            st = "+" if rng.random() < 0.5 else "-"
            tm = rss._stutter(seq, rng, rss.SHAPES[shape][st])
            r = synth.reads(tm, 1, err=0.01, seed=rng.randrange(1 << 30), strand_mix=False)[0]
            rec = ReadRecord(f"r{seed}_{i}", r.seq if st == "+" else rc(r.seq), r.qual)
            out.extend(categorize_reads([rec], ANCH, S).spanning)
    return out


def test_polyclonal_parent_slippage_resolves_s1_s2_s3_and_c8_parent() -> None:
    """Polyclonal shadows (normal, ONT C10, 45u/45u equal-len pb/mix, C8 parent) resolve with parent consensuses."""
    from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
    from muc_one_span.hybrid.slippage import verify_slippage_with_parents

    in_20 = ["X", "A", "X", "B", "X", "C", "X", "D", "X", "E", "X"]
    p20 = synth.allele(in_20)
    m1 = LengthModel(
        peaks=[LengthPeak(float(len(p20)), 400, _spans_from_seq(p20, 400, seed=301))],
        rejected=[
            {
                "center_bp": float(len(p20) - UNIT),
                "units": 19,
                "support": 60,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=[],
        total=460,
    )
    sh1 = _poly_reads(in_20, 60, 302)
    assert (
        verify_slippage_with_parents(
            m1, m1.peaks[0].members + sh1, {0: [p20]}, S, UNIT, repeat_dict=synth.RD
        ).relabeled
        == 1
    )
    assert m1.gate_relevant_rejections == []

    # s2-like C10 parent under ONT stutter: averaged consensus recovers C10 template with 0 false positives.
    in_35 = _rich_inner(26)
    c10 = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations["insCCC_benign"]["changes"])
    in_c10 = [*in_35[:11], c10, *in_35[12:]]
    p_c10 = synth.allele(in_c10)
    import random

    from muc_one_span.hybrid.align import rc
    from muc_one_span.hybrid.spans import ReadRecord
    from tests.unit.hybrid import test_run_site_safety as rss

    rng = random.Random(303)
    p_c10_reads = []
    for i in range(500):
        st = "+" if rng.random() < 0.5 else "-"
        r = synth.reads(
            rss._stutter(p_c10, rng, rss.SHAPES["ont_saturating_plus"][st]),
            1,
            err=0.01,
            seed=rng.randrange(1 << 30),
            strand_mix=False,
        )[0]
        p_c10_reads.append(ReadRecord(f"p{i}", r.seq if st == "+" else rc(r.seq), r.qual))
    p_c10_sp = categorize_reads(p_c10_reads, ANCH, S).spanning
    sh_c10 = _poly_reads(in_c10, 50, 304, skip_idx=11, shape="ont_saturating_plus")
    m2 = fit_length_model(p_c10_sp + sh_c10, S, ANCH)
    assert any(r.get("reason") == "support_below_threshold" for r in m2.rejected)
    assert (
        verify_slippage_with_parents(
            m2, p_c10_sp + sh_c10, {0: [p_c10]}, S, UNIT, repeat_dict=synth.RD
        ).relabeled
        == 1
    )
    assert m2.gate_relevant_rejections == []

    # C8 (dupC) parent's own polyclonal -1u slippage resolves cleanly.
    c8 = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"])
    in_c8 = [*in_35[:11], c8, *in_35[12:]]
    p_c8 = synth.allele(in_c8)
    m_c8 = LengthModel(
        peaks=[LengthPeak(float(len(p_c8)), 400, _spans_from_seq(p_c8, 400, seed=309))],
        rejected=[
            {
                "center_bp": float(len(p_c8) - UNIT),
                "units": 34,
                "support": 60,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=[],
        total=460,
    )
    sh_c8 = _poly_reads(in_c8, 60, 310, skip_idx=11)
    assert (
        verify_slippage_with_parents(
            m_c8, m_c8.peaks[0].members + sh_c8, {0: [p_c8]}, S, UNIT, repeat_dict=synth.RD
        ).relabeled
        == 1
    )
    assert m_c8.gate_relevant_rejections == []

    # s3-like 45u/45u equal-length diploid parents: shadow from minor parent pb or mixed pa+pb resolves via verify_slippage_with_parents.
    in_a = _rich_inner(36)
    in_b = list(in_a)
    in_b[10], in_b[20], in_b[25] = "E", "A", "C"
    pa, pb = synth.allele(in_a), synth.allele(in_b)
    sh_mix = _poly_reads(in_a, 25, 305) + _poly_reads(in_b, 25, 306)
    p_reads = _spans_from_seq(pa, 200, seed=307) + _spans_from_seq(pb, 200, seed=308)
    m3 = LengthModel(
        peaks=[LengthPeak(float(len(pa)), len(p_reads), list(p_reads))],
        rejected=[
            {
                "center_bp": float(len(pa) - UNIT),
                "units": 44,
                "support": 50,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=[],
        total=450,
    )
    assert (
        verify_slippage_with_parents(
            m3, p_reads + sh_mix, {0: [pa, pb]}, S, UNIT, repeat_dict=synth.RD
        ).relabeled
        == 1
    )
    assert m3.gate_relevant_rejections == []
