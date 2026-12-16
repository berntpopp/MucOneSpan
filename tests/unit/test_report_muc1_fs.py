"""Wave 2C regression tests for report.py & report.html.j2 MUC1-fs and benign in-frame handling."""

from __future__ import annotations

from dataclasses import replace

import pytest

from muc_one_span.classify import classify_sequence
from muc_one_span.config import apply_mutation, load_repeat_dictionary
from muc_one_span.report import compute_clinical_decision, generate_report

RD = load_repeat_dictionary()


def _base_summary(a1_cls: dict, a2_cls: dict | None = None) -> dict:
    return {
        "run_status": {"status": "completed"},
        "alleles": {
            "allele_1": {
                "length": 45,
                "canonical_repeats": 36,
                "reads": 400,
                "spanning_reads": 400,
                "depth_status": "adequate",
                "depth_basis": "spanning_reads",
                "depth_threshold": 30,
                "selection_status": "resolved",
                "length_status": "consistent_with_consensus_contig",
                "independent_haplotype_evidence": True,
                "phase_status": "phased",
                "consensus_concordance_fraction": 0.992,
                "classification_confidence_status": "not_applicable_dictionary_fit_heuristic",
            },
            "allele_2": {
                "length": 60,
                "canonical_repeats": 51,
                "reads": 300,
                "spanning_reads": 300,
                "depth_status": "adequate",
                "depth_basis": "spanning_reads",
                "depth_threshold": 30,
                "selection_status": "resolved",
                "length_status": "consistent_with_consensus_contig",
                "independent_haplotype_evidence": True,
                "phase_status": "phased",
                "consensus_concordance_fraction": 0.991,
                "classification_confidence_status": "not_applicable_dictionary_fit_heuristic",
            },
            "homozygous": False,
        },
        "classifications": {
            "allele_1": a1_cls,
            "allele_2": a2_cls
            or {"structure": "1 2 3 4 5 X 6 7 8 9", "mutations": [], "ambiguous_bases": 0},
        },
    }


def test_confirmed_benign_in_frame_yields_negative_and_never_pathogenic(tmp_path) -> None:
    ins_ccc = apply_mutation(RD.repeats["X"], RD.mutations["insCCC_benign"]["changes"])
    units = [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 36), "6", "7", "8", "9"]]
    units[15] = ins_ccc
    cls = classify_sequence("".join(units), RD)
    (mut,) = cls["mutations_detected"]
    mut["read_support"] = {"status": "supported", "alt": 380, "n": 400, "llr": 120.5}
    a1_cls = {
        "structure": cls["structure"],
        "mutations": [mut],
        "ambiguous_bases": 0,
        "muc1_fs": cls["muc1_fs"],
    }
    summary = _base_summary(a1_cls)
    decision = compute_clinical_decision(summary)
    assert decision["state"] == "NO_PATHOGENIC_VARIANT_DETECTED"
    assert len(decision["benign_mutations"]) == 1
    assert any("benign in-frame" in d.lower() for d in decision["details"])

    html = generate_report(summary, tmp_path / "benign.html", repeat_dict=RD).read_text()
    assert ">NEGATIVE</span>" in html
    assert "Benign in-frame (0 mod 3)" in html
    assert "Exploratory / Research-Use Only" in html
    assert "http://" not in html and "https://" not in html


def test_benign_in_frame_with_low_depth_or_novel_inframe_stays_inconclusive() -> None:
    # Unresolved/novel 18bp insertion (HG002-like): NOT a benign dictionary template -> INCONCLUSIVE.
    novel_inframe = {
        "repeat_index": 70,
        "closest_type": "7",
        "mutation_type": "novel",
        "template_match": False,
        "frameshift": False,
        "produces_muc1_fs": False,
        "reading_frame_shift": "in_frame",
        "localization_status": "ambiguous",
        "read_support": {"status": "supported", "alt": 200, "n": 205},
    }
    assert (
        compute_clinical_decision(_base_summary({"mutations": [novel_inframe]}))["state"]
        == "INCONCLUSIVE"
    )

    # Confirmed benign in-frame on a low-depth allele -> INCONCLUSIVE (fail closed).
    benign_mut = {
        "repeat_index": 16,
        "closest_type": "X",
        "mutation_name": "insCCC_benign",
        "mutation_type": "benign_inframe",
        "template_match": True,
        "frameshift": False,
        "produces_muc1_fs": False,
        "reading_frame_shift": "in_frame",
        "localization_status": "resolved",
        "read_support": {"status": "supported", "alt": 10, "n": 10},
    }
    low_depth = _base_summary({"mutations": [benign_mut]})
    low_depth["alleles"]["allele_1"]["depth_status"] = "low"
    assert compute_clinical_decision(low_depth)["state"] == "INCONCLUSIVE"


@pytest.mark.parametrize("inherit_only", [False, True])
def test_minus1_plus2_and_premature_stop_never_call_pathogenic(
    tmp_path, inherit_only: bool
) -> None:
    # 1. -1/+2 non-MUC1-fs frameshift (even with forced template_match + supported!)
    minus1_mut: dict = {
        "repeat_index": 15,
        "closest_type": "X",
        "mutation_name": "synthetic_del1",
        "template_match": True,
        "frameshift": True,
        "localization_status": "resolved",
        "read_support": {"status": "supported", "alt": 390, "n": 400},
    }
    minus1_fs = {
        "reading_frame_shift": "+2_mod3",
        "produces_muc1_fs": False,
        "ptc_in_exon2": False,
        "ptc_offset_post_vntr_bp": None,
        "premature_stop_before_canonical_ptc": False,
        "has_canonical_muc1_fs_tail": False,
        "frameshift_repeat_index": 15,
        "downstream_frameshifted_repeats": 30,
        "total_vntr_units": 45,
        "total_vntr_aa": 900,
        "muc1_fs_vntr_aa": 0,
        "post_vntr_fs_tail_aa": 0,
        "muc1_fs_translated_aa": 0,
        "total_mutant_protein_aa": None,
        "exploratory_research_use_only": True,
    }
    if not inherit_only:
        minus1_mut["reading_frame_shift"] = "+2_mod3"
        minus1_mut["produces_muc1_fs"] = False
    s_minus1 = _base_summary({"mutations": [minus1_mut], "muc1_fs": minus1_fs})
    d_minus1 = compute_clinical_decision(s_minus1)
    assert d_minus1["state"] == "INCONCLUSIVE"
    assert any("+2/-1 mod 3" in r for r in d_minus1["details"])

    # 2. Downstream +1-frame premature-stop-truncated dupC (even with template_match + supported!)
    trunc_mut: dict = {
        "repeat_index": 10,
        "closest_type": "X",
        "mutation_name": "dupC",
        "template_match": True,
        "frameshift": True,
        "localization_status": "resolved",
        "read_support": {"status": "supported", "alt": 390, "n": 400},
    }
    trunc_fs = {
        **minus1_fs,
        "reading_frame_shift": "+1_mod3",
        "ptc_in_exon2": True,
        "ptc_offset_post_vntr_bp": -600,
        "premature_stop_before_canonical_ptc": True,
    }
    if not inherit_only:
        trunc_mut["reading_frame_shift"] = "+1_mod3"
        trunc_mut["produces_muc1_fs"] = False
        trunc_mut["premature_stop_before_canonical_ptc"] = True
    s_trunc = _base_summary({"mutations": [trunc_mut], "muc1_fs": trunc_fs})
    d_trunc = compute_clinical_decision(s_trunc)
    assert d_trunc["state"] == "INCONCLUSIVE"
    assert any("premature stop" in r.lower() for r in d_trunc["details"])

    if not inherit_only:
        html_m1 = generate_report(s_minus1, tmp_path / "m1.html", repeat_dict=RD).read_text()
        assert "Non-MUC1-fs (-1/+2)" in html_m1
        assert ">Tier A<" not in html_m1
        html_tr = generate_report(s_trunc, tmp_path / "tr.html", repeat_dict=RD).read_text()
        assert "Truncated (+1 PTC)" in html_tr
        assert "-600 bp (premature)" in html_tr
        assert "+-600" not in html_tr
        assert ">Tier A<" not in html_tr

        compound_mut = {
            "repeat_index": 10,
            "closest_type": "X",
            "mutation_name": "dupC",
            "template_match": True,
            "frameshift": True,
            "reading_frame_shift": "+1_mod3",
            "produces_muc1_fs": False,
            "premature_stop_before_canonical_ptc": False,
            "localization_status": "resolved",
            "read_support": {"status": "supported", "alt": 390, "n": 400},
        }
        html_cmp = generate_report(
            _base_summary({"mutations": [compound_mut]}), tmp_path / "cmp.html", repeat_dict=RD
        ).read_text()
        assert 'badge-warning">Non-MUC1-fs<' in html_cmp
        assert 'badge-danger">Frameshift<' not in html_cmp


def test_hybrid_tier_a_repeat_dict_forwarding_and_exploratory_html(tmp_path) -> None:
    # C:dupA requires repeat_dict unit C sequence to compute repeat_form 59A[2]>59A[3] (None on X).
    dupa = apply_mutation(RD.repeats["C"], RD.mutations["dupA"]["changes"])
    a1_units = [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 36), "6", "7", "8", "9"]]
    a1_units[17] = dupa
    cls1 = classify_sequence("".join(a1_units), RD)
    a2_units = [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 51), "6", "7", "8", "9"]]
    cls2 = classify_sequence("".join(a2_units), RD)

    (mut,) = cls1["mutations_detected"]
    mut["read_support"] = {"status": "supported", "alt": 360, "n": 400, "llr": 95.4}
    mut["vcf_support"] = False
    mut["vcf_support_status"] = "not_applicable_read_consensus"

    summary = _base_summary(
        {
            "structure": cls1["structure"],
            "mutations": [mut],
            "ambiguous_bases": 0,
            "muc1_fs": cls1["muc1_fs"],
        },
        {
            "structure": cls2["structure"],
            "mutations": [],
            "ambiguous_bases": 0,
            "muc1_fs": cls2["muc1_fs"],
        },
    )
    decision = compute_clinical_decision(summary)
    assert decision["state"] == "PATHOGENIC"
    fs_sum = decision["muc1_fs_summary"]
    assert fs_sum["exploratory_research_use_only"] is True
    assert fs_sum["wt_allele_repeats"] == 60
    assert fs_sum["mutant_allele_repeats"] == 45
    assert fs_sum["frameshift_repeat_index"] == 18
    assert fs_sum["muc1_fs_translated_aa"] > 0
    assert all("dispersion" not in k for k in fs_sum)
    # Diagnostic banner text must never hardcode prognostic risk cutoffs.
    assert "780" not in decision["summary"]
    assert all("780" not in d for d in decision["details"])

    # Verify custom repeat_dict is actually forwarded into enrich_mutation_record
    custom_rd = replace(RD, repeats={**RD.repeats})
    html = generate_report(
        summary, tmp_path / "hybrid_dupa.html", repeat_dict=custom_rd
    ).read_text()
    assert ">PATHOGENIC</span>" in html
    assert "Tier A" in html
    assert "MUC1-fs (+1 mod 3)" in html
    assert "Exon-2 PTC (+92 bp)" in html
    assert "59A[2]&gt;59A[3]" in html or "59A[2]>59A[3]" in html
    assert "LLR 95.4 (360/400)" in html
    assert "Exploratory / Research-Use Only" in html
    assert "Localization dispersion QC" not in html
    assert "780" not in html


def test_report_renders_when_ptc_offset_is_none_or_short_right_flank(tmp_path) -> None:
    # 1. Explicit regression for Jinja None >= 0 TypeError when ptc_in_exon2=True & offset=None
    none_offset_fs = {
        "reading_frame_shift": "+1_mod3",
        "produces_muc1_fs": False,
        "ptc_in_exon2": True,
        "ptc_offset_post_vntr_bp": None,
        "premature_stop_before_canonical_ptc": False,
        "has_canonical_muc1_fs_tail": False,
        "frameshift_repeat_index": 12,
        "downstream_frameshifted_repeats": 20,
        "total_vntr_units": 32,
        "total_vntr_aa": 640,
        "muc1_fs_vntr_aa": 0,
        "post_vntr_fs_tail_aa": 0,
        "muc1_fs_translated_aa": 0,
        "total_mutant_protein_aa": None,
        "exploratory_research_use_only": True,
        "exploratory_note": "Exploratory/research-use note",
    }
    html_none = generate_report(
        _base_summary({"mutations": [], "muc1_fs": none_offset_fs}),
        tmp_path / "none_offset.html",
        repeat_dict=RD,
    ).read_text()
    assert "<td>" in html_none and "N/A" in html_none

    # 2. End-to-end short right flank (<95 bp) classification & report rendering
    dupc = apply_mutation(RD.repeats["X"], RD.mutations["dupC"]["changes"])
    a1_units = [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 20), "6", "7", "8", "9"]]
    a1_units[10] = dupc
    short_rd = replace(RD, flanking_right=RD.flanking_right[:60])
    cls = classify_sequence("".join(a1_units), short_rd)
    (mut,) = cls["mutations_detected"]
    mut["read_support"] = {"status": "supported", "alt": 380, "n": 400, "llr": 110.0}
    summary_short = _base_summary(
        {
            "structure": cls["structure"],
            "mutations": [mut],
            "ambiguous_bases": 0,
            "muc1_fs": cls["muc1_fs"],
        }
    )
    decision_short = compute_clinical_decision(summary_short)
    assert decision_short["state"] != "NO_PATHOGENIC_VARIANT_DETECTED"
    assert decision_short["muc1_fs_summary"]["ptc_status"] == "unassessable_short_right_flank"
    assert decision_short["muc1_fs_summary"]["ptc_offset_post_vntr_bp"] is None

    html_short = generate_report(
        summary_short, tmp_path / "short_flank.html", repeat_dict=short_rd
    ).read_text()
    assert "short right flank" in html_short
    assert html_short.count("Unassessable (short right flank)") == 2
    assert "Non-MUC1-fs" not in html_short


def test_report_renders_compound_cis_frameshift_without_contradiction(tmp_path) -> None:
    x = RD.repeats["X"]
    del_c = x[:58] + x[59:]
    del_g = x[:25] + x[26:]
    a1_units = [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 20), "6", "7", "8", "9"]]
    a1_units[9] = del_c
    a1_units[14] = del_g
    cls1 = classify_sequence("".join(a1_units), RD)
    a2_units = [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 20), "6", "7", "8", "9"]]
    cls2 = classify_sequence("".join(a2_units), RD)

    muts = cls1["mutations_detected"]
    for mut in muts:
        mut["read_support"] = {"status": "supported", "alt": 350, "n": 400}

    summary = _base_summary(
        {
            "structure": cls1["structure"],
            "mutations": muts,
            "ambiguous_bases": 0,
            "muc1_fs": cls1["muc1_fs"],
        },
        {
            "structure": cls2["structure"],
            "mutations": [],
            "ambiguous_bases": 0,
            "muc1_fs": cls2["muc1_fs"],
        },
    )
    decision = compute_clinical_decision(summary)
    assert decision["state"] != "NO_PATHOGENIC_VARIANT_DETECTED"
    fs_sum = decision["muc1_fs_summary"]
    assert fs_sum["produces_muc1_fs"] is True
    assert fs_sum["reading_frame_shift"] == "+1_mod3"
    assert fs_sum["compound_muc1_fs"] is True
    assert fs_sum["compound_frameshift_review"] is True
    assert fs_sum["exploratory_research_use_only"] is True

    html = generate_report(summary, tmp_path / "compound_cis.html", repeat_dict=RD).read_text()
    assert "Compound cis review" in html
    assert "Compound cis MUC1-fs (+1 mod 3)" in html
    assert "Compound cis frameshift review:" in html
    assert "Non-MUC1-fs (-1/+2)" not in html
    assert "Exon-2 PTC (+92 bp)" in html
