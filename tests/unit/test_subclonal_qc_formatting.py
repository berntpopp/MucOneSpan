"""Focused tests for subclonal_qc flank guards and VAF-unavailable formatting."""

from __future__ import annotations

from muc_one_span.subclonal_qc import (
    _extract_repeat_unit,
    _repeat_unit_from_site,
    subclonal_qc_reasons,
)


def test_flank_sites_never_produce_bogus_repeat_unit_1() -> None:
    assert _repeat_unit_from_site(("flank_left", 37), 60) is None
    assert _repeat_unit_from_site(("flank_right", 41), 60) is None
    assert _repeat_unit_from_site(("col", 37), 60) == 1
    assert _repeat_unit_from_site(("ins", 60), 60) == 1

    flank_rec = {
        "repeat": None,
        "kind": "flank_left",
        "pos": 37,
        "site": ("flank_left", 37),
    }
    assert _extract_repeat_unit(flank_rec, 60) is None

    flank_right_rec = {
        "kind": "flank_right",
        "pos": 41,
        "site": ("flank_right", 41),
    }
    assert _extract_repeat_unit(flank_right_rec, 60) is None


def test_subclonal_qc_reasons_vaf_unavailable_formatting() -> None:
    base = {
        "source": "run_minor",
        "allele": "allele_1",
        "repeat_unit_1based": 12,
        "minor_reads": 15,
        "total_reads": 100,
    }
    both_none = subclonal_qc_reasons({"candidates": [{**base}]})
    assert len(both_none) == 1
    assert "VAF unavailable;" in both_none[0]
    assert "()" not in both_none[0]
    assert "(;" not in both_none[0]

    share_only = subclonal_qc_reasons(
        {"candidates": [{**base, "stutter_deconvolved_share": 0.135}]}
    )
    assert "VAF unavailable (stutter-deconvolved share 0.1350);" in share_only[0]
    assert "(;" not in share_only[0]

    vaf_only = subclonal_qc_reasons(
        {
            "candidates": [
                {
                    **base,
                    "vaf_point_estimate": 0.15,
                    "vaf_ci95_low": 0.0865,
                    "vaf_ci95_high": 0.2353,
                }
            ]
        }
    )
    assert "VAF 0.1500 (95% Clopper-Pearson CI 0.0865-0.2353);" in vaf_only[0]

    vaf_and_share = subclonal_qc_reasons(
        {
            "candidates": [
                {
                    **base,
                    "vaf_point_estimate": 0.15,
                    "vaf_ci95_low": 0.0865,
                    "vaf_ci95_high": 0.2353,
                    "stutter_deconvolved_share": 0.135,
                }
            ]
        }
    )
    assert (
        "VAF 0.1500 (95% Clopper-Pearson CI 0.0865-0.2353; stutter-deconvolved share 0.1350);"
        in vaf_and_share[0]
    )
