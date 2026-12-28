"""Focused settings contracts for CallingSettings (#70) and AlleleSelectionSettings (#76)."""

from __future__ import annotations

import json
from dataclasses import fields
from pathlib import Path
from typing import Any

import pytest

from muc_one_span.settings import (
    DEFAULT_SETTINGS,
    AlleleSelectionSettings,
    CallingSettings,
    load_settings,
    settings_as_dict,
)


def test_haploid_min_informative_ad_default_and_last_field_order() -> None:
    calling_fields = [f.name for f in fields(CallingSettings)]
    assert calling_fields[-1] == "haploid_min_informative_ad"
    assert DEFAULT_SETTINGS.calling.haploid_min_informative_ad == 3
    positional = CallingSettings("alt_sample", True)
    assert positional.sample_name == "alt_sample"
    assert positional.read_phase is True
    assert positional.haploid_min_informative_ad == 3


@pytest.mark.parametrize("bad_value", [0, -1, True, 3.0, "3"])
def test_haploid_min_informative_ad_rejects_invalid_values(bad_value: Any) -> None:
    with pytest.raises(ValueError, match=r"calling\.haploid_min_informative_ad"):
        CallingSettings(haploid_min_informative_ad=bad_value)


def test_haploid_min_informative_ad_roundtrips_json(tmp_path: Path) -> None:
    path = tmp_path / "settings.json"
    path.write_text(json.dumps({"schema_version": 1, "calling": {"haploid_min_informative_ad": 5}}))
    loaded = load_settings(path)
    assert loaded.calling.haploid_min_informative_ad == 5
    path.write_text(json.dumps(settings_as_dict(loaded)))
    assert load_settings(path) == loaded


def test_dominance_zero_primary_extra_reads_zero_roundtrips(tmp_path: Path) -> None:
    settings = AlleleSelectionSettings(dominance_zero_primary_extra_reads=0)
    assert settings.dominance_zero_primary_extra_reads == 0
    with pytest.raises(ValueError, match="dominance_zero_primary_extra_reads"):
        AlleleSelectionSettings(dominance_zero_primary_extra_reads=-1)

    path = tmp_path / "settings.json"
    path.write_text(
        json.dumps(
            {"schema_version": 1, "allele_selection": {"dominance_zero_primary_extra_reads": 0}}
        )
    )
    loaded = load_settings(path)
    assert loaded.allele_selection.dominance_zero_primary_extra_reads == 0


@pytest.mark.parametrize(
    ("tolerance", "repeat_bp", "valid"),
    [
        (15, 60, True),
        (29, 60, True),
        (30, 60, False),
        (31, 60, False),
        (24, 50, True),
        (25, 50, False),
    ],
)
def test_allele_selection_validate_repeat_length(
    tolerance: int, repeat_bp: int, valid: bool
) -> None:
    settings = AlleleSelectionSettings(read_length_split_unit_tolerance_bp=tolerance)
    if valid:
        settings.validate_repeat_length(repeat_bp)
    else:
        with pytest.raises(ValueError, match="read_length_split_unit_tolerance_bp"):
            settings.validate_repeat_length(repeat_bp)
