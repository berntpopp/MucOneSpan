"""Tests for Exon-2 MUC1-fs translation, exploratory metrics, and clinical gates."""

from __future__ import annotations

import pytest

from muc_one_span.classify import classify_sequence
from muc_one_span.clinical_gates import is_benign_in_frame, mutation_blockers
from muc_one_span.config import RepeatDictionary, apply_mutation, load_repeat_dictionary
from muc_one_span.muc1_fs import (
    EXON1_EXON2_5P_AA_SHORT,
    EXON2_3P_LEN_BP,
    EXON2_SPLICE_DONOR,
    MUC1FS_PTC_OFFSET_BP,
    MUC1FS_TAIL_AA,
    analyze_exon2_frameshift,
    dna_to_protein,
    exploratory_stratum_780,
    localization_dispersion_qc,
    reading_frame_shift_label,
    summarize_diploid_frameshift,
)


@pytest.fixture(scope="module")
def rd() -> RepeatDictionary:
    return load_repeat_dictionary()


def _build_allele(
    rd: RepeatDictionary,
    inner: list[str],
    *,
    mut_pos_1based: int | None = None,
    mut_seq: str | None = None,
) -> tuple[str, list[str], list[int]]:
    symbols = ["1", "2", "3", "4", "5", *inner, "6", "7", "8", "9"]
    seqs = [rd.repeats[s] for s in symbols]
    if mut_pos_1based is not None and mut_seq is not None:
        seqs[mut_pos_1based - 1] = mut_seq
    return "".join(seqs), symbols, [len(s) for s in seqs]


def test_exon2_flank_boundaries_match_spec(rd: RepeatDictionary) -> None:
    assert rd.flanking_right[MUC1FS_PTC_OFFSET_BP : MUC1FS_PTC_OFFSET_BP + 3] == "TGA"
    assert rd.flanking_right[EXON2_3P_LEN_BP : EXON2_3P_LEN_BP + 6] == EXON2_SPLICE_DONOR


def test_wildtype_in_frame_produces_no_muc1_fs(rd: RepeatDictionary) -> None:
    vntr, symbols, lengths = _build_allele(rd, ["X"] * 40)
    res = analyze_exon2_frameshift(
        vntr,
        rd.flanking_right,
        repeat_symbols=symbols,
        repeat_lengths=lengths,
        repeats_dict=rd.repeats,
    )
    assert res.reading_frame_shift == "in_frame"
    assert res.produces_muc1_fs is False
    assert res.ptc_in_exon2 is False
    assert res.ptc_offset_post_vntr_bp is None
    assert res.premature_stop_before_canonical_ptc is False
    assert res.frameshift_repeat_index is None
    assert res.muc1_fs_translated_aa == 0
    assert res.total_vntr_units == 49
    assert res.total_vntr_aa == 49 * 20
    assert res.exploratory_research_use_only is True


def test_dupc_at_repeat_20_matches_muconeup_exact_aa_math(rd: RepeatDictionary) -> None:
    # 60 total units (5 pre + 51 X + 4 after), dupC at repeat 20 -> 40 downstream repeats.
    dupc = apply_mutation(rd.repeats["X"], rd.mutations["dupC"]["changes"])
    vntr, symbols, lengths = _build_allele(rd, ["X"] * 51, mut_pos_1based=20, mut_seq=dupc)
    res = analyze_exon2_frameshift(
        vntr,
        rd.flanking_right,
        repeat_symbols=symbols,
        repeat_lengths=lengths,
        repeats_dict=rd.repeats,
        mutated_repeat_index=20,
    )
    assert res.reading_frame_shift == "+1_mod3"
    assert res.produces_muc1_fs is True
    assert res.ptc_in_exon2 is True
    assert res.ptc_offset_post_vntr_bp == MUC1FS_PTC_OFFSET_BP
    assert res.premature_stop_before_canonical_ptc is False
    assert res.has_canonical_muc1_fs_tail is True
    assert res.fs_peptide_tail == MUC1FS_TAIL_AA
    assert res.frameshift_repeat_index == 20
    assert res.downstream_frameshifted_repeats == 40
    assert res.post_vntr_fs_tail_aa == 31
    assert res.muc1_fs_vntr_aa == 800
    assert res.muc1_fs_translated_aa == 831
    assert res.total_mutant_protein_aa == EXON1_EXON2_5P_AA_SHORT + 60 * 20 + 31


def test_all_12_canonical_pathogenic_mutations_produce_muc1_fs(rd: RepeatDictionary) -> None:
    real_muts = [name for name, m in rd.mutations.items() if m.get("type", "real") == "real"]
    assert len(real_muts) == 12
    for name in real_muts:
        parent = rd.mutations[name]["allowed_repeats"][0]
        mut_seq = apply_mutation(rd.repeats[parent], rd.mutations[name]["changes"])
        inner = ["X"] * 10 + [parent] + ["X"] * 10
        vntr, _, _ = _build_allele(rd, inner, mut_pos_1based=16, mut_seq=mut_seq)
        cls = classify_sequence(vntr, rd)
        assert cls["muc1_fs"]["produces_muc1_fs"] is True, name
        assert cls["muc1_fs"]["reading_frame_shift"] == "+1_mod3", name
        assert cls["muc1_fs"]["ptc_offset_post_vntr_bp"] == 92, name
        muts = cls["mutations_detected"]
        assert len(muts) == 1 and muts[0]["produces_muc1_fs"] is True, name


def test_all_4_benign_inframe_mutations_never_produce_muc1_fs(rd: RepeatDictionary) -> None:
    benign = [name for name, m in rd.mutations.items() if m.get("type") == "benign_inframe"]
    assert len(benign) == 4
    for name in benign:
        parent = rd.mutations[name]["allowed_repeats"][0]
        mut_seq = apply_mutation(rd.repeats[parent], rd.mutations[name]["changes"])
        vntr, _, _ = _build_allele(rd, ["X"] * 15, mut_pos_1based=10, mut_seq=mut_seq)
        cls = classify_sequence(vntr, rd)
        assert cls["muc1_fs"]["produces_muc1_fs"] is False, name
        assert cls["muc1_fs"]["reading_frame_shift"] == "in_frame", name
        (mut,) = cls["mutations_detected"]
        assert mut["mutation_type"] == "benign_inframe"
        assert mut["frameshift"] is False
        assert mut["produces_muc1_fs"] is False
        # Without read/VCF support -> not confirmed benign yet
        assert is_benign_in_frame(mut) is False
        # With explicit read support -> confirmed benign, still blocked from PATHOGENIC
        supported_mut = {**mut, "read_support": {"status": "supported"}}
        assert is_benign_in_frame(supported_mut) is True
        assert mutation_blockers(supported_mut) != []


def test_minus1_plus2_non_muc1_fs_frameshift_never_pathogenic(rd: RepeatDictionary) -> None:
    # -1 bp deletion in repeat X (net -1 == +2 mod 3): non-MUC1-fs frameshift.
    x = rd.repeats["X"]
    del1 = x[:58] + x[59:]
    vntr, _, _ = _build_allele(rd, ["X"] * 20, mut_pos_1based=12, mut_seq=del1)
    cls = classify_sequence(vntr, rd)
    assert cls["muc1_fs"]["reading_frame_shift"] == "+2_mod3"
    assert cls["muc1_fs"]["produces_muc1_fs"] is False
    assert cls["muc1_fs"]["muc1_fs_translated_aa"] == 0
    (mut,) = cls["mutations_detected"]
    assert mut["frameshift"] is True
    assert mut["reading_frame_shift"] == "+2_mod3"
    assert mut["produces_muc1_fs"] is False
    # Even if artificially marked template_match + supported, clinical gate MUST reject PATHOGENIC.
    forced = {
        **mut,
        "mutation_name": "synthetic_del1",
        "template_match": True,
        "read_support": {"status": "supported"},
    }
    blockers = mutation_blockers(forced)
    assert any("+2/-1 mod 3" in b for b in blockers)


def test_downstream_plus1_nonsense_snp_truncates_before_canonical_ptc(rd: RepeatDictionary) -> None:
    # dupC at repeat 10 (+1 frame) + downstream SNP in repeat 15 creating a +1-frame TGA stop.
    dupc = apply_mutation(rd.repeats["X"], rd.mutations["dupC"]["changes"])
    x = rd.repeats["X"]
    # In +1 frame after dupC, codons start at offset 2 within each downstream 60-bp repeat.
    # Place TGA at indices 20..23 (offset 20 % 3 == 2 -> exact +1-frame codon!).
    nonsense_unit = x[:20] + "TGA" + x[23:]
    _, symbols, _ = _build_allele(rd, ["X"] * 20)
    seqs = [rd.repeats[s] for s in symbols]
    seqs[9] = dupc
    seqs[14] = nonsense_unit
    truncated_vntr = "".join(seqs)
    cls = classify_sequence(truncated_vntr, rd)
    assert cls["muc1_fs"]["reading_frame_shift"] == "+1_mod3"
    assert cls["muc1_fs"]["ptc_in_exon2"] is True
    assert cls["muc1_fs"]["premature_stop_before_canonical_ptc"] is True
    assert cls["muc1_fs"]["produces_muc1_fs"] is False
    assert cls["muc1_fs"]["muc1_fs_translated_aa"] == 0
    dupc_mut = next(m for m in cls["mutations_detected"] if m.get("mutation_name") == "dupC")
    assert dupc_mut["produces_muc1_fs"] is False
    assert dupc_mut["premature_stop_before_canonical_ptc"] is True
    forced = {**dupc_mut, "read_support": {"status": "supported"}}
    blockers = mutation_blockers(forced)
    assert any("premature stop" in b.lower() for b in blockers)


def test_repeat1_upstream_plus1_hits_internal_tga(rd: RepeatDictionary) -> None:
    # Repeat 1 has an internal +1-frame TGA at 1-based pos 45..47; a +1 insertion at pos 10 stops there.
    rep1 = rd.repeats["1"]
    mut_rep1 = rep1[:10] + "C" + rep1[10:]
    vntr, symbols, lengths = _build_allele(rd, ["X"] * 15, mut_pos_1based=1, mut_seq=mut_rep1)
    res = analyze_exon2_frameshift(
        vntr,
        rd.flanking_right,
        repeat_symbols=symbols,
        repeat_lengths=lengths,
        repeats_dict=rd.repeats,
        mutated_repeat_index=1,
    )
    assert res.reading_frame_shift == "+1_mod3"
    assert res.ptc_in_exon2 is True
    assert res.premature_stop_before_canonical_ptc is True
    assert res.ptc_offset_post_vntr_bp is not None and res.ptc_offset_post_vntr_bp < 0
    assert res.produces_muc1_fs is False


def test_compound_plus1_and_minus1_restores_frame(rd: RepeatDictionary) -> None:
    dupc = apply_mutation(rd.repeats["X"], rd.mutations["dupC"]["changes"])
    x = rd.repeats["X"]
    del1 = x[:58] + x[59:]
    _, symbols, _ = _build_allele(rd, ["X"] * 20)
    seqs = [rd.repeats[s] for s in symbols]
    seqs[9] = dupc
    seqs[14] = del1
    cls = classify_sequence("".join(seqs), rd)
    assert cls["muc1_fs"]["reading_frame_shift"] == "in_frame"
    assert cls["muc1_fs"]["produces_muc1_fs"] is False
    for m in cls["mutations_detected"]:
        assert m["produces_muc1_fs"] is False


def test_diploid_summary_and_exploratory_stratum_and_dispersion_qc(rd: RepeatDictionary) -> None:
    dupc = apply_mutation(rd.repeats["X"], rd.mutations["dupC"]["changes"])
    vntr_mut, sym_m, len_m = _build_allele(rd, ["X"] * 51, mut_pos_1based=20, mut_seq=dupc)
    vntr_wt, sym_w, len_w = _build_allele(rd, ["X"] * 36)
    res_mut = analyze_exon2_frameshift(
        vntr_mut,
        rd.flanking_right,
        repeat_symbols=sym_m,
        repeat_lengths=len_m,
        repeats_dict=rd.repeats,
        mutated_repeat_index=20,
    )
    res_wt = analyze_exon2_frameshift(
        vntr_wt,
        rd.flanking_right,
        repeat_symbols=sym_w,
        repeat_lengths=len_w,
        repeats_dict=rd.repeats,
    )
    summary = summarize_diploid_frameshift([res_wt, res_mut], record_ids=["allele_1", "allele_2"])
    assert summary["produces_muc1_fs"] is True
    assert summary["wt_allele_repeats"] == 45
    assert summary["mut_allele_repeats"] == 60
    assert summary["mutant_allele_repeats"] == 60
    assert summary["muc1_fs_translated_aa"] == 831
    assert summary["exploratory_research_use_only"] is True
    assert exploratory_stratum_780(831, True) == ">780aa"
    assert exploratory_stratum_780(780, True) == "<=780aa"
    assert exploratory_stratum_780(0, False) is None

    tight = localization_dispersion_qc([20, 20, 20, 21, 20, 19], consensus_repeat_index=20)
    assert tight["status"] == "tight" and tight["dispersed"] is False
    assert tight["within_1_unit_fraction"] == 1.0
    wide = localization_dispersion_qc([10, 15, 20, 25, 30], consensus_repeat_index=20)
    assert wide["status"] == "dispersed" and wide["dispersed"] is True
    assert localization_dispersion_qc([])["status"] == "unavailable"
    assert dna_to_protein("ATGGCTTAA") == "MA"
    assert reading_frame_shift_label(-1) == "+2_mod3"
    assert reading_frame_shift_label(-5) == "+1_mod3"


def test_segment_vntr_unit_bounds_absorbs_terminal_insertion_dupa(rd: RepeatDictionary) -> None:
    from muc_one_span.muc1_fs import segment_vntr_unit_bounds, summarize_summary_muc1_fs

    dupa = apply_mutation(rd.repeats["X"], rd.mutations["dupA"]["changes"])
    vntr, symbols, lengths = _build_allele(rd, ["X"] * 15, mut_pos_1based=10, mut_seq=dupa)
    bounds = segment_vntr_unit_bounds(vntr, set(rd.repeats.values()), unit_len=60)
    assert [bounds[i + 1] - bounds[i] for i in range(len(bounds) - 1)] == lengths
    # Without explicit repeat_lengths, analyze_exon2_frameshift recovers exact unit count and index
    res = analyze_exon2_frameshift(vntr, rd.flanking_right, repeats_dict=rd.repeats)
    assert res.total_vntr_units == len(symbols)
    assert res.frameshift_repeat_index == 10
    assert res.produces_muc1_fs is True

    # summarize_summary_muc1_fs returns None for legacy summaries without muc1_fs
    assert summarize_summary_muc1_fs({"classifications": {"allele_1": {"mutations": []}}}) is None


@pytest.mark.parametrize(("alt_base", "expected_junction_aa"), [("G", "G"), ("C", "R"), ("T", "C")])
def test_repeat9_final_base_synonymous_snp_stays_pathogenic_muc1_fs(
    rd: RepeatDictionary, alt_base: str, expected_junction_aa: str
) -> None:
    """Repeat-9 60A>G/C/T changes only the junction codon (TCA synonymous in WT); stays MUC1-fs."""
    from muc_one_span.muc1_fs import MUC1FS_TAIL_CORE_AA

    dupc = apply_mutation(rd.repeats["X"], rd.mutations["dupC"]["changes"])
    rep9 = rd.repeats["9"]
    assert rep9.endswith("TCA")
    mut_rep9 = rep9[:-1] + alt_base
    symbols = ["1", "2", "3", "4", "5", *(["X"] * 20), "6", "7", "8", "9"]
    seqs = [rd.repeats[s] for s in symbols]
    seqs[14] = dupc
    seqs[-1] = mut_rep9
    vntr = "".join(seqs)
    res = analyze_exon2_frameshift(
        vntr,
        rd.flanking_right,
        repeat_symbols=symbols,
        repeat_lengths=[len(s) for s in seqs],
        repeats_dict=rd.repeats,
        mutated_repeat_index=15,
    )
    assert res.has_canonical_muc1_fs_tail is True
    assert res.produces_muc1_fs is True
    assert res.fs_peptide_tail == expected_junction_aa + MUC1FS_TAIL_CORE_AA


def test_exact_dp_segmentation_not_hijacked_by_repeat7_and_matches_closest_repeat(
    rd: RepeatDictionary,
) -> None:
    """Exact backward DP avoids +42bp Repeat-7 phase hijack and infers closest canonical repeat."""
    from muc_one_span.muc1_fs import segment_vntr_unit_bounds

    x = rd.repeats["X"]
    x_snp = x[:10] + ("A" if x[10] != "A" else "T") + x[11:]
    vntr_snp, _, lengths_snp = _build_allele(
        rd, ["X", "X", "X", "X", "X"], mut_pos_1based=7, mut_seq=x_snp
    )
    bounds = segment_vntr_unit_bounds(vntr_snp, set(rd.repeats.values()), unit_len=60)
    assert [bounds[i + 1] - bounds[i] for i in range(len(bounds) - 1)] == lengths_snp

    for mut_name, parent in (("del18_31", "X"), ("ins25bp", "X"), ("insC_pos23", "A")):
        mut_seq = apply_mutation(rd.repeats[parent], rd.mutations[mut_name]["changes"])
        inner = ["X"] * 5 + [parent] + ["X"] * 14
        vntr, symbols, lengths = _build_allele(rd, inner, mut_pos_1based=11, mut_seq=mut_seq)
        exact = analyze_exon2_frameshift(
            vntr,
            rd.flanking_right,
            repeat_symbols=symbols,
            repeat_lengths=lengths,
            repeats_dict=rd.repeats,
            mutated_repeat_index=11,
        )
        raw = analyze_exon2_frameshift(vntr, rd.flanking_right, repeats_dict=rd.repeats)
        assert raw.total_vntr_units == exact.total_vntr_units == len(symbols), mut_name
        assert raw.frameshift_repeat_index == exact.frameshift_repeat_index == 11, mut_name
        assert raw.muc1_fs_translated_aa == exact.muc1_fs_translated_aa, mut_name
