"""Unit tests for Wave-2 subclonal_qc, compound cis fail-closed gates, and stoichiometry skew."""

from __future__ import annotations

import json
import random
from dataclasses import replace
from pathlib import Path
from typing import Any
from unittest.mock import patch

from muc_one_span.classify import classify_sequence
from muc_one_span.clinical_gates import (
    compound_frameshift_reasons,
    genomic_stoichiometry_warnings,
    mutation_blockers,
)
from muc_one_span.config import apply_mutation, load_repeat_dictionary
from muc_one_span.hybrid.stats import clopper_pearson_ci
from muc_one_span.pipeline_tail import finish_run
from muc_one_span.report import compute_clinical_decision, generate_report
from muc_one_span.settings import DEFAULT_SETTINGS
from muc_one_span.subclonal_qc import extract_subclonal_qc

RD = load_repeat_dictionary()


def _allele_dict(length: int = 45, reads: int = 200, **overrides: Any) -> dict[str, Any]:
    return {
        "length": length,
        "canonical_repeats": length - 9,
        "reads": reads,
        "spanning_reads": reads,
        "depth_status": "adequate",
        "depth_basis": "spanning_reads",
        "depth_threshold": 30,
        "selection_status": "resolved",
        "length_status": "consistent_with_consensus_contig",
        "independent_haplotype_evidence": True,
        "phase_status": "phased",
        **overrides,
    }


def _resolved_summary(*, mutations_a1: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    return {
        "run_status": {"status": "completed"},
        "alleles": {
            "allele_1": _allele_dict(45, 200),
            "allele_2": _allele_dict(60, 200),
            "homozygous": False,
        },
        "classifications": {
            "allele_1": {"mutations": mutations_a1 or [], "ambiguous_bases": 0},
            "allele_2": {"mutations": [], "ambiguous_bases": 0},
        },
    }


def _dupc_mut(alt: int = 180, n: int = 200) -> dict[str, Any]:
    return {
        "repeat_index": 15,
        "mutation_name": "dupC",
        "template_match": True,
        "frameshift": True,
        "produces_muc1_fs": True,
        "reading_frame_shift": "+1_mod3",
        "localization_status": "resolved",
        "read_support": {"status": "supported", "alt": alt, "n": n},
    }


def _binomial_draw(rng: random.Random, n: int, p: float) -> int:
    return sum(1 for _ in range(n) if rng.random() < p)


def test_extract_run_minor_flank_subclone_and_unconfirmed_run_site() -> None:
    summary = _resolved_summary()
    summary["alleles"]["allele_1"]["selection_status"] = "unresolved_run_minor"
    summary["hybrid"] = {
        "unit_bp": 60,
        "unresolved_sites": [
            {
                "basis": "run_minor",
                "allele": "allele_1",
                "site": ("run", 14 * 60),
                "major": 7,
                "minor": 8,
                "plus_reads": 12,
                "minus_reads": 13,
                "minor_reads": 25,
                "n": 200,
                "share": 0.145,
                "share_lower_bound": 0.095,
            },
            {
                "source": "unconfirmed_run_site",
                "repeat": 22,
                "major": 7,
                "minor": 8,
                "af": 0.1,
                "n": 100,
            },
        ],
        "rejected_peaks": [
            {
                "center_bp": 2640.0,
                "units": 44,
                "support": 30,
                "reason": "support_below_threshold",
                "flank_subclone": True,
                "parent_units": 45,
                "delta_units": -1,
                "plus_reads": 14,
                "minus_reads": 16,
                "parent_support": 200,
                "unit": 18,
                "share": 0.14,
            }
        ],
    }

    qc = extract_subclonal_qc(summary)
    assert qc is not None
    assert qc["exploratory_research_use_only"] is True
    by_src = {c["source"]: c for c in qc["candidates"]}
    assert set(by_src) == {"run_minor", "flank_subclone", "unconfirmed_run_site"}

    rm = by_src["run_minor"]
    assert rm["allele"] == "allele_1"
    assert rm["repeat_unit_1based"] == 15
    assert rm["plus_reads"] == 12
    assert rm["minus_reads"] == 13
    assert rm["minor_reads"] == 25
    assert rm["total_reads"] == 200
    assert rm["stutter_deconvolved_share"] == 0.145
    assert rm["vaf_point_estimate"] == round(25 / 200, 4)
    lo_rm, hi_rm = clopper_pearson_ci(25, 200, alpha=0.05)
    assert rm["vaf_ci95_low"] == round(lo_rm, 4)
    assert rm["vaf_ci95_high"] == round(hi_rm, 4)
    assert rm["vaf_ci95_low"] <= rm["vaf_point_estimate"] <= rm["vaf_ci95_high"]
    assert rm["exploratory_research_use_only"] is True

    fs = by_src["flank_subclone"]
    assert fs["allele"] == "allele_1"  # uniquely matched via parent_units=45
    assert fs["repeat_unit_1based"] == 18
    assert fs["plus_reads"] == 14
    assert fs["minus_reads"] == 16
    assert fs["minor_reads"] == 30
    assert fs["total_reads"] == 230  # parent_support (200) + minor_reads (30)
    assert fs["stutter_deconvolved_share"] == 0.14
    lo_fs, hi_fs = clopper_pearson_ci(30, 230, alpha=0.05)
    assert fs["vaf_ci95_low"] == round(lo_fs, 4)
    assert fs["vaf_ci95_high"] == round(hi_fs, 4)
    assert fs["vaf_ci95_low"] <= fs["vaf_point_estimate"] <= fs["vaf_ci95_high"]

    urs = by_src["unconfirmed_run_site"]
    assert urs["repeat_unit_1based"] == 22
    assert urs["plus_reads"] is None
    assert urs["minus_reads"] is None
    assert urs["minor_reads"] == 10
    assert urs["total_reads"] == 100
    assert urs["stutter_deconvolved_share"] is None
    assert urs["vaf_ci95_low"] <= urs["vaf_point_estimate"] <= urs["vaf_ci95_high"]


def test_flank_subclone_reason_length_model_and_shadow_peak_and_in_run() -> None:
    # 1. length_model.rejected fallback with reason == "flank_subclone"
    s_lm = _resolved_summary()
    s_lm["hybrid"] = {
        "length_model": {
            "rejected": [
                {
                    "reason": "flank_subclone",
                    "support": 12,
                    "plus_reads": 5,
                    "minus_reads": 7,
                    "parent_support": 108,
                    "sites": [{"repeat": 11, "share": 0.11}],
                }
            ]
        }
    }
    qc_lm = extract_subclonal_qc(s_lm)
    assert qc_lm is not None
    c_lm = qc_lm["candidates"][0]
    assert c_lm["source"] == "flank_subclone"
    assert c_lm["repeat_unit_1based"] == 11
    assert c_lm["minor_reads"] == 12
    assert c_lm["total_reads"] == 120
    assert c_lm["stutter_deconvolved_share"] == 0.11

    # 2. Unconfirmed -1u shadow peak (KDE support_below_threshold without flank_subclone flag)
    s_sh = _resolved_summary()
    s_sh["hybrid"] = {
        "read_categories": {"spanning": 425},
        "rejected_peaks": [
            {"center_bp": 2640.0, "units": 44, "support": 25, "reason": "support_below_threshold"}
        ],
    }
    qc_sh = extract_subclonal_qc(s_sh)
    assert qc_sh is not None
    c_sh = qc_sh["candidates"][0]
    assert c_sh["source"] == "flank_subclone"
    assert c_sh["allele"] == "allele_1"
    assert c_sh["minor_reads"] == 25
    assert c_sh["total_reads"] == 225  # allele_1 spanning_reads (200) + 25

    # 3. Within-run signature (insG: C7 -> C4 with observation == "in_run")
    s_ir = _resolved_summary()
    s_ir["hybrid"] = {
        "unit_bp": 60,
        "unresolved_sites": [
            {
                "basis": "unconfirmed_run_minor",
                "site": ("run", 600),
                "major": 7,
                "minor": 4,
                "observation": "in_run",
                "minor_reads": 20,
                "n": 200,
                "share": 0.12,
            }
        ],
    }
    qc_ir = extract_subclonal_qc(s_ir)
    assert qc_ir is not None and qc_ir["candidates"][0]["source"] == "run_minor"
    assert qc_ir["candidates"][0]["repeat_unit_1based"] == 11


def test_clopper_pearson_empirical_coverage_above_95_percent() -> None:
    """Empirical 95% Clopper-Pearson CI coverage across 5%, 10%, 15%, 25% binomial draws."""
    rng = random.Random(20261216)
    n_reads = 200
    n_trials = 2000
    ci_cache: dict[int, tuple[float, float]] = {}
    for true_p in (0.05, 0.10, 0.15, 0.25):
        covered = 0
        for _ in range(n_trials):
            k = _binomial_draw(rng, n_reads, true_p)
            if k not in ci_cache:
                summary = {
                    "hybrid": {
                        "unresolved_sites": [
                            {
                                "source": "run_minor",
                                "repeat": 10,
                                "major": 7,
                                "minor": 8,
                                "minor_reads": k,
                                "n": n_reads,
                            }
                        ]
                    }
                }
                qc = extract_subclonal_qc(summary)
                if qc is not None:
                    cand = qc["candidates"][0]
                    lo, hi = cand["vaf_ci95_low"], cand["vaf_ci95_high"]
                    assert lo <= cand["vaf_point_estimate"] <= hi
                else:
                    lo_raw, hi_raw = clopper_pearson_ci(k, n_reads, alpha=0.05)
                    lo, hi = round(lo_raw, 4), round(hi_raw, 4)
                ci_cache[k] = (lo, hi)
            lo, hi = ci_cache[k]
            if lo <= true_p <= hi:
                covered += 1
        assert covered / n_trials >= 0.95, f"p={true_p}: coverage {covered / n_trials:.4f} < 0.95"


def test_subclonal_qc_absent_on_clean_negative_and_pathogenic_and_never_leaves_inconclusive() -> (
    None
):
    # 1. Clean NEGATIVE (including non-subclonal pcr_slippage and 0 mod 3 / SNV sites)
    clean_neg = _resolved_summary()
    clean_neg["hybrid"] = {
        "unit_bp": 60,
        "rejected_peaks": [
            {"units": 44, "support": 18, "reason": "pcr_slippage"},
            {"units": 30, "support": 4, "reason": "noise"},
        ],
        "unresolved_sites": [
            {
                "source": "run_minor",
                "repeat": 8,
                "major": 7,
                "minor": 10,
                "minor_reads": 15,
                "n": 150,
            },
            {
                "source": "unconfirmed_run_site",
                "site": ("col", 120),
                "major": "A",
                "minor": "G",
                "minor_reads": 15,
                "n": 150,
            },
        ],
    }
    assert extract_subclonal_qc(clean_neg) is None
    dec_neg = compute_clinical_decision(clean_neg)
    assert dec_neg["state"] == "NO_PATHOGENIC_VARIANT_DETECTED"
    assert dec_neg["subclonal_qc"] is None

    # 2. Confirmed PATHOGENIC (single dupC, and Task 15k split_bases == ["single_event"])
    dupc_mut = _dupc_mut()
    clean_pos = _resolved_summary(mutations_a1=[dupc_mut])
    clean_pos["hybrid"] = {
        "unit_bp": 60,
        "split_bases": ["single_event"],
        "unresolved_sites": [{"basis": "single_event", "repeat": 15, "minor_reads": 20, "n": 200}],
    }
    assert extract_subclonal_qc(clean_pos) is None
    dec_pos = compute_clinical_decision(clean_pos)
    assert dec_pos["state"] == "PATHOGENIC"
    assert dec_pos["subclonal_qc"] is None

    # 3. Invariant: when subclonal_qc is emitted, decision NEVER leaves INCONCLUSIVE
    forced = _resolved_summary(mutations_a1=[dupc_mut])
    forced["hybrid"] = {
        "unit_bp": 60,
        "unresolved_sites": [
            {
                "basis": "run_minor",
                "allele": "allele_2",
                "repeat": 12,
                "major": 7,
                "minor": 8,
                "plus_reads": 6,
                "minus_reads": 6,
                "minor_reads": 12,
                "n": 100,
            }
        ],
    }
    dec_forced = compute_clinical_decision(forced)
    assert dec_forced["state"] == "INCONCLUSIVE"
    assert dec_forced["subclonal_qc"] is not None
    assert any(
        "Clopper-Pearson CI" in d and "fail-closed INCONCLUSIVE" in d for d in dec_forced["details"]
    )


def test_compound_frameshift_review_blocks_both_negative_and_pathogenic(tmp_path: Path) -> None:
    # 1. Even with forced template_match + supported, compound cis flags MUST block PATHOGENIC
    comp_mut = {
        "repeat_index": 10,
        "closest_type": "X",
        "mutation_name": "synthetic_del1",
        "template_match": True,
        "frameshift": True,
        "reading_frame_shift": "+1_mod3",
        "produces_muc1_fs": True,
        "compound_muc1_fs": True,
        "compound_frameshift_review": True,
        "localization_status": "resolved",
        "read_support": {"status": "supported", "alt": 180, "n": 200},
    }
    assert any("compound cis" in b.lower() for b in mutation_blockers(comp_mut))
    dec_comp = compute_clinical_decision(_resolved_summary(mutations_a1=[comp_mut]))
    assert dec_comp["state"] == "INCONCLUSIVE"
    assert any("Compound cis MUC1-fs frameshift" in d for d in dec_comp["details"])

    # 2. Even with empty mutations list, allele/summary compound_frameshift_review blocks silent NEGATIVE
    empty_comp = _resolved_summary()
    empty_comp["classifications"]["allele_1"]["muc1_fs"] = {
        "reading_frame_shift": "+1_mod3",
        "produces_muc1_fs": False,
        "compound_muc1_fs": False,
        "compound_frameshift_review": True,
        "exploratory_research_use_only": True,
        "exploratory_note": "Exploratory",
    }
    assert compound_frameshift_reasons(empty_comp)
    dec_empty = compute_clinical_decision(empty_comp)
    assert dec_empty["state"] == "INCONCLUSIVE"
    assert any("compound frameshift review required" in d.lower() for d in dec_empty["details"])

    # 3. End-to-end classify -> compute_clinical_decision -> generate_report on delC + delG in cis
    x = RD.repeats["X"]
    units = [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 20), "6", "7", "8", "9"]]
    units[9] = x[:58] + x[59:]
    units[14] = x[:25] + x[26:]
    cls = classify_sequence("".join(units), RD)
    for mut in cls["mutations_detected"]:
        mut["read_support"] = {"status": "supported", "alt": 190, "n": 200}
    summary = _resolved_summary(mutations_a1=cls["mutations_detected"])
    summary["classifications"]["allele_1"]["structure"] = cls["structure"]
    summary["classifications"]["allele_1"]["muc1_fs"] = cls["muc1_fs"]
    decision = compute_clinical_decision(summary)
    assert decision["state"] == "INCONCLUSIVE"
    html = generate_report(summary, tmp_path / "compound.html", repeat_dict=RD).read_text()
    assert ">INCONCLUSIVE</span>" in html
    assert "Compound cis review" in html
    assert "Compound cis frameshift review:" in html

    # 4. Canonical single dupC + benign insCCC_benign remains PATHOGENIC (100% invariant)
    dupc = apply_mutation(x, RD.mutations["dupC"]["changes"])
    ins_ccc = apply_mutation(x, RD.mutations["insCCC_benign"]["changes"])
    units_canon = [
        RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 20), "6", "7", "8", "9"]
    ]
    units_canon[9] = dupc
    units_canon[14] = ins_ccc
    cls_canon = classify_sequence("".join(units_canon), RD)
    for mut in cls_canon["mutations_detected"]:
        mut["read_support"] = {"status": "supported", "alt": 190, "n": 200}
    s_canon = _resolved_summary(mutations_a1=cls_canon["mutations_detected"])
    s_canon["classifications"]["allele_1"]["structure"] = cls_canon["structure"]
    s_canon["classifications"]["allele_1"]["muc1_fs"] = cls_canon["muc1_fs"]
    assert compute_clinical_decision(s_canon)["state"] == "PATHOGENIC"


def test_genomic_stoichiometry_skew_surfaces_warning(tmp_path: Path) -> None:
    skew = {
        "ratio": 4.0,
        "threshold": 3.0,
        "allele_reads": [400, 100],
        "warning": True,
    }
    s_neg = _resolved_summary()
    s_neg["hybrid"] = {"assay": "genomic", "genomic_stoichiometry_skew": skew}
    assert genomic_stoichiometry_warnings(s_neg)
    dec_neg = compute_clinical_decision(s_neg)
    assert dec_neg["state"] == "NO_PATHOGENIC_VARIANT_DETECTED"
    assert len(dec_neg["warnings"]) == 1
    assert "4.00:1" in dec_neg["warnings"][0]
    assert any("stoichiometry skew" in d.lower() for d in dec_neg["details"])

    # Does NOT suppress a valid confirmed PATHOGENIC mutation
    s_pos = _resolved_summary(mutations_a1=[_dupc_mut(alt=390, n=400)])
    s_pos["hybrid"] = {"assay": "genomic", "genomic_stoichiometry_skew": skew}
    dec_pos = compute_clinical_decision(s_pos)
    assert dec_pos["state"] == "PATHOGENIC"
    assert any("stoichiometry skew" in d.lower() for d in dec_pos["details"])
    html = generate_report(s_pos, tmp_path / "skew.html", repeat_dict=RD).read_text()
    assert ">PATHOGENIC</span>" in html
    assert "stoichiometry skew" in html.lower()

    # Non-warning skew produces no caveat
    s_ok = _resolved_summary()
    s_ok["hybrid"] = {"assay": "genomic", "genomic_stoichiometry_skew": {**skew, "warning": False}}
    assert genomic_stoichiometry_warnings(s_ok) == []
    assert compute_clinical_decision(s_ok)["warnings"] == []


def test_rs4072037_passthrough_is_safe_and_leaves_muc1_fs_untouched(tmp_path: Path) -> None:
    a1_units = [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 20), "6", "7", "8", "9"]]
    a1_units[9] = apply_mutation(RD.repeats["X"], RD.mutations["dupC"]["changes"])
    cls = classify_sequence("".join(a1_units), RD)
    expected_aa = cls["muc1_fs"]["muc1_fs_translated_aa"]
    cls["mutations_detected"][0]["read_support"] = {"status": "supported", "alt": 190, "n": 200}

    summary = _resolved_summary(mutations_a1=cls["mutations_detected"])
    summary["classifications"]["allele_1"]["structure"] = cls["structure"]
    summary["classifications"]["allele_1"]["muc1_fs"] = cls["muc1_fs"]
    summary["alleles"]["allele_1"]["rs4072037"] = {
        "rs4072037_allele": "G",
        "predicted_n_terminal_isoform": "34_aa",
        "status": "assessed",
        "depth": 200,
        "alt_support": 196,
        "exploratory_research_use_only": True,
    }
    summary["alleles"]["allele_2"]["rs4072037"] = {
        "rs4072037_allele": None,
        "predicted_n_terminal_isoform": None,
        "status": "unassessable_primer_overlap",
        "depth": 0,
        "alt_support": 0,
        "exploratory_research_use_only": True,
    }

    decision = compute_clinical_decision(summary)
    assert decision["state"] == "PATHOGENIC"
    assert decision["muc1_fs_summary"]["muc1_fs_translated_aa"] == expected_aa
    assert decision["rs4072037"]["allele_1"]["predicted_n_terminal_isoform"] == "34_aa"
    assert decision["rs4072037"]["allele_2"]["status"] == "unassessable_primer_overlap"

    html = generate_report(summary, tmp_path / "rs4072037.html", repeat_dict=RD).read_text()
    assert ">PATHOGENIC</span>" in html


def test_pipeline_tail_finish_run_writes_and_omits_subclonal_qc(tmp_path: Path) -> None:
    wt_seq = "".join(
        [RD.repeats[s] for s in ["1", "2", "3", "4", "5", *(["X"] * 12), "6", "7", "8", "9"]]
    )
    fa1 = tmp_path / "allele_1.fa"
    fa1.write_text(f">allele_1\n{wt_seq}\n")
    settings = replace(DEFAULT_SETTINGS, run=replace(DEFAULT_SETTINGS.run, engine="hybrid"))

    # 1. With subclonal candidate: written to summary["subclonal_qc"] and summary.json
    sub_out = tmp_path / "subclone"
    sub_out.mkdir()
    alleles = {
        "allele_1": _allele_dict(21, 200, selection_status="unresolved_run_minor"),
        "homozygous": False,
    }
    hybrid_block = {
        "engine": "hybrid",
        "unit_bp": 60,
        "unresolved_sites": [
            {
                "source": "run_minor",
                "allele": "allele_1",
                "repeat": 10,
                "major": 7,
                "minor": 8,
                "plus_reads": 15,
                "minus_reads": 15,
                "minor_reads": 30,
                "n": 250,
                "share": 0.135,
            }
        ],
    }
    summary_sub = finish_run(
        out=sub_out,
        input_path="sample.fastq",
        rd=RD,
        settings=settings,
        alleles_result=alleles,
        consensus_paths={"allele_1": fa1},
        vcf_paths={},
        tool_versions={"edlib": "1.3.9"},
        configuration_record={},
        report=True,
        bam_path=None,
        fasta_path=None,
        extra_summary={"hybrid": hybrid_block},
    )
    assert "subclonal_qc" in summary_sub
    assert summary_sub["subclonal_qc"]["exploratory_research_use_only"] is True
    disk_sub = json.loads((sub_out / "summary.json").read_text())
    assert disk_sub["subclonal_qc"]["candidates"][0]["minor_reads"] == 30
    assert disk_sub["subclonal_qc"]["candidates"][0]["total_reads"] == 250
    assert (sub_out / "report.html").exists()
    html = (sub_out / "report.html").read_text()
    assert ">INCONCLUSIVE</span>" in html
    assert "Clopper-Pearson CI" in html

    # 2. Clean NEGATIVE without subclonal candidate: omitted from summary & summary.json
    clean_out = tmp_path / "clean"
    clean_out.mkdir()
    alleles_clean = {
        "allele_1": {**alleles["allele_1"], "selection_status": "resolved"},
        "homozygous": False,
    }
    with patch("muc_one_span.report.generate_report") as mock_rep:
        summary_clean = finish_run(
            out=clean_out,
            input_path="clean.fastq",
            rd=RD,
            settings=settings,
            alleles_result=alleles_clean,
            consensus_paths={"allele_1": fa1},
            vcf_paths={},
            tool_versions={},
            configuration_record={},
            report=False,
            bam_path=None,
            fasta_path=None,
            extra_summary={"hybrid": {"engine": "hybrid", "unit_bp": 60, "rejected_peaks": []}},
        )
    mock_rep.assert_not_called()
    assert "subclonal_qc" not in summary_clean
    disk_clean = json.loads((clean_out / "summary.json").read_text())
    assert "subclonal_qc" not in disk_clean


def test_subclonal_qc_edge_branches_and_filters() -> None:
    # 3'-boundary insertion coordinate, residual_sites +1 mod 3 vs SNP/-1bp del, and unconfirmed read_support
    s = _resolved_summary()
    s["alleles"]["allele_1"]["residual_sites"] = [
        {"site": ("ins", 600), "ref": "", "alt": "C", "af": 0.12, "n": 100},
        {"pos": 601, "ref": "A", "alt": "G", "af": 0.15, "n": 100},  # SNP -> ignored
        {"pos": 602, "ref": "C", "alt": "-", "af": 0.15, "n": 100},  # -1bp -> ignored
    ]
    s["classifications"]["allele_2"]["mutations"] = [
        {
            "repeat_index": 25,
            "frameshift": True,
            "reading_frame_shift": "+1_mod3",
            "read_support": {"status": "not_supported", "alt": 15, "n": 100},
        }
    ]
    s["hybrid"] = {
        "unit_bp": 60,
        "unresolved_sites": [
            {
                "basis": "unconfirmed_single_site",
                "site": ("ins", 600),
                "major": "",
                "minor": "G",
                "minor_reads": 12,
                "n": 100,
            },
            {
                "basis": "run_minor",
                "repeat": 8,
                "major": 7,
                "minor": 6,
                "minor_reads": 15,
                "n": 100,
            },  # +2 mod 3 ignored
        ],
    }
    qc = extract_subclonal_qc(s)
    assert qc is not None
    assert len(qc["candidates"]) == 2
    assert {c["repeat_unit_1based"] for c in qc["candidates"]} == {10, 25}

    # Pre-existing subclonal_qc backfills Clopper-Pearson CI when omitted
    pre = {
        "subclonal_qc": {
            "candidates": [{"source": "run_minor", "minor_reads": 15, "total_reads": 150}]
        }
    }
    qc_pre = extract_subclonal_qc(pre)
    assert (
        qc_pre is not None
        and qc_pre["candidates"][0]["vaf_ci95_low"]
        < 0.10
        < qc_pre["candidates"][0]["vaf_ci95_high"]
    )

    # Summary-level compound_frameshift_review & skew missing-reads branch
    s_sum = _resolved_summary()
    s_sum["muc1_fs_summary"] = {"compound_frameshift_review": True, "primary_allele": "allele_2"}
    s_sum["hybrid"] = {"genomic_stoichiometry_skew": {"ratio": 4.5, "warning": True}}
    dec = compute_clinical_decision(s_sum)
    assert dec["state"] == "INCONCLUSIVE"
    assert any("Allele 2: Multiple frameshift indels" in d for d in dec["details"])
    assert any("4.50:1" in w for w in dec["warnings"])
