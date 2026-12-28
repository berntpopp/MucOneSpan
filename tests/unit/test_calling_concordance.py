"""Mocked unit tests for per-allele calling, same-length phasing, and haploid filter wiring."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from muc_one_span.calling import (
    _haploid_filter,
    call_variants_per_allele,
    disambiguate_same_length_alleles,
)
from muc_one_span.settings import CallingSettings


class TestCallVariantsPerAllele:
    """Tests for call_variants_per_allele."""

    def _make_alleles_heterozygous(self):
        return {
            "homozygous": False,
            "allele_1": {
                "length": 60,
                "reads": 200,
                "canonical_repeats": 51,
                "contig_name": "contig_51",
                "cluster_contigs": ["contig_50", "contig_51", "contig_52"],
            },
            "allele_2": {
                "length": 80,
                "reads": 150,
                "canonical_repeats": 71,
                "contig_name": "contig_71",
                "cluster_contigs": ["contig_70", "contig_71", "contig_72"],
            },
        }

    def _make_alleles_homozygous(self):
        return {
            "homozygous": True,
            "allele_1": {
                "length": 60,
                "reads": 400,
                "canonical_repeats": 51,
                "contig_name": "contig_51",
                "cluster_contigs": ["contig_50", "contig_51", "contig_52"],
            },
            "allele_2": {
                "length": 60,
                "reads": 0,
                "canonical_repeats": 51,
                "contig_name": "contig_51",
                "cluster_contigs": ["contig_50", "contig_51", "contig_52"],
            },
        }

    @patch("muc_one_span.vcf.run_tool")
    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_heterozygous_processes_both_alleles(
        self, mock_run_tool, _mock_pipe, mock_vcf_tool, tmp_path
    ):
        """For a heterozygous sample, both allele_1 and allele_2 are processed."""
        mock_run_tool.return_value = ""
        mock_vcf_tool.side_effect = lambda cmd: "SAMPLE\n" if "-l" in cmd else ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()
        alleles = self._make_alleles_heterozygous()

        result = call_variants_per_allele(bam, ref, alleles, tmp_path)

        assert "allele_1" in result
        assert "allele_2" in result

    @patch("muc_one_span.vcf.run_tool")
    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_homozygous_skips_allele_2(self, mock_run_tool, _mock_pipe, mock_vcf_tool, tmp_path):
        """For a homozygous sample, allele_2 is skipped."""
        mock_run_tool.return_value = ""
        mock_vcf_tool.side_effect = lambda cmd: "SAMPLE\n" if "-l" in cmd else ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()
        alleles = self._make_alleles_homozygous()

        result = call_variants_per_allele(bam, ref, alleles, tmp_path)

        assert "allele_1" in result
        assert "allele_2" not in result

    @patch("muc_one_span.vcf.run_tool")
    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_returns_dict_of_vcf_paths(self, mock_run_tool, _mock_pipe, mock_vcf_tool, tmp_path):
        """Results map allele keys to Path objects."""
        mock_run_tool.return_value = ""
        mock_vcf_tool.side_effect = lambda cmd: "SAMPLE\n" if "-l" in cmd else ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()
        alleles = self._make_alleles_heterozygous()

        result = call_variants_per_allele(bam, ref, alleles, tmp_path)

        for _key, path in result.items():
            assert isinstance(path, Path)

    @patch("muc_one_span.vcf.run_tool")
    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_fallback_contig_name_from_length(
        self, mock_run_tool, _mock_pipe, mock_vcf_tool, tmp_path
    ):
        """When contig_name is absent, falls back to contig_<length>."""
        mock_run_tool.return_value = ""
        mock_vcf_tool.side_effect = lambda cmd: "SAMPLE\n" if "-l" in cmd else ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()
        alleles = {
            "homozygous": True,
            "allele_1": {
                "length": 60,
                "reads": 200,
                "canonical_repeats": 51,
                "cluster_contigs": ["contig_51"],
            },
            "allele_2": {
                "length": 60,
                "reads": 0,
                "canonical_repeats": 51,
                "cluster_contigs": ["contig_51"],
            },
        }

        result = call_variants_per_allele(bam, ref, alleles, tmp_path)
        assert "allele_1" in result

    @patch("muc_one_span.vcf.run_tool")
    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_platform_and_preset_threaded_through(
        self, mock_run_tool, mock_pipe, mock_vcf_tool, tmp_path
    ):
        """platform and preset are forwarded: minimap2 gets -x lr:hq, clair3 gets --platform=ont."""
        mock_run_tool.return_value = ""
        mock_vcf_tool.side_effect = lambda cmd: "SAMPLE\n" if "-l" in cmd else ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()
        alleles = self._make_alleles_heterozygous()

        call_variants_per_allele(bam, ref, alleles, tmp_path, platform="ont", preset="lr:hq")

        all_calls = [c[0][0] for c in mock_run_tool.call_args_list]
        minimap2_calls = [
            cmd for call in mock_pipe.call_args_list for cmd in call.args[0] if cmd[0] == "minimap2"
        ]
        clair3_calls = [cmd for cmd in all_calls if cmd[0] == "run_clair3.sh"]

        assert minimap2_calls, "minimap2 was not called"
        minimap2_cmd = minimap2_calls[0]
        x_idx = minimap2_cmd.index("-x")
        assert minimap2_cmd[x_idx + 1] == "lr:hq"

        assert clair3_calls, "run_clair3.sh was not called"
        assert any("--platform=ont" in cmd for cmd in clair3_calls)


@pytest.fixture
def bypass_read_phasing():
    with patch(
        "muc_one_span.calling.phase_same_length_reads",
        side_effect=lambda vcf, *args: (vcf, {"status": "not_needed"}),
    ):
        yield


@pytest.mark.usefixtures("bypass_read_phasing")
class TestDisambiguateSameLengthAlleles:
    """Tests for disambiguate_same_length_alleles."""

    @patch("muc_one_span.vcf.run_tool", return_value="")
    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool", return_value="")
    @patch("muc_one_span.calling.parse_vcf_genotypes", return_value=[])
    @pytest.mark.parametrize("stale", [False, True])
    def test_empty_variants_leave_identity_unresolved(
        self, mock_geno, mock_run, _mock_pipe, mock_vcf_tool, tmp_path, stale
    ):
        alleles = {
            "allele_1": {"contig_name": "contig_51", "cluster_contigs": ["contig_51"]},
            "allele_2": {"contig_name": "contig_51", "cluster_contigs": ["contig_51"]},
        }
        if stale:
            alleles["allele_2"].update(
                vcf_path="old.vcf.gz",
                consensus_haplotype=2,
                sequence_source="old:GT2",
                vntr_phase_status="distinct_genotype_candidates",
                independent_haplotype_evidence=True,
                phase_status="phased",
                consensus_context={"full_consensus_path": "old.fa"},
            )
        result = disambiguate_same_length_alleles(
            tmp_path / "bam", tmp_path / "ref.fa", alleles, tmp_path
        )
        assert "allele_1" in result
        assert "homozygous" not in result
        assert alleles["sequence_identity_status"] == "unresolved"
        assert alleles["allele_1"]["genotype_status"] == "no_retained_variants"
        assert alleles["allele_2"]["reconstruction_status"] == "not_separately_resolved"
        assert alleles["allele_2"]["candidate_duplicate_of"] == "allele_1"
        assert not alleles["allele_2"]["independent_haplotype_evidence"]
        assert alleles["allele_2"]["phase_status"] != "phased"
        for field in (
            "vcf_path",
            "consensus_haplotype",
            "sequence_source",
            "consensus_context",
            "vntr_phase_status",
        ):
            assert field not in alleles["allele_2"]

    @patch("muc_one_span.vcf.run_tool", return_value="")
    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool", return_value="")
    @patch(
        "muc_one_span.calling.parse_vcf_genotypes",
        return_value=[{"chrom": "c", "pos": 100, "ref": "A", "alt": "T", "genotype": "0/1"}],
    )
    def test_het_variants_returns_two_alleles(
        self, mock_geno, mock_run, _mock_pipe, mock_vcf_tool, tmp_path
    ):
        alleles = {
            "allele_1": {"contig_name": "contig_51", "cluster_contigs": ["contig_51"]},
            "allele_2": {"contig_name": "contig_51", "cluster_contigs": ["contig_51"]},
        }
        result = disambiguate_same_length_alleles(
            tmp_path / "bam", tmp_path / "ref.fa", alleles, tmp_path
        )
        assert "allele_1" in result
        assert "allele_2" in result
        assert "homozygous" not in result
        assert alleles["allele_1"]["phase_status"] == "single_heterozygous_unordered"
        assert alleles["allele_1"]["consensus_haplotype"] == 1
        assert alleles["allele_2"]["consensus_haplotype"] == 2

    @patch("muc_one_span.vcf.run_tool", return_value="")
    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool", return_value="")
    @patch("muc_one_span.calling.parse_vcf_genotypes", return_value=[])
    def test_platform_and_preset_threaded_through(
        self, mock_geno, mock_run, mock_pipe, mock_vcf_tool, tmp_path
    ):
        """platform and preset are forwarded: minimap2 gets -x lr:hq, clair3 gets --platform=ont."""
        alleles = {
            "allele_1": {"contig_name": "contig_51", "cluster_contigs": ["contig_51"]},
            "allele_2": {"contig_name": "contig_51", "cluster_contigs": ["contig_51"]},
        }
        disambiguate_same_length_alleles(
            tmp_path / "bam",
            tmp_path / "ref.fa",
            alleles,
            tmp_path,
            platform="ont",
            preset="lr:hq",
        )

        all_calls = [c[0][0] for c in mock_run.call_args_list]
        minimap2_calls = [
            cmd for call in mock_pipe.call_args_list for cmd in call.args[0] if cmd[0] == "minimap2"
        ]
        clair3_calls = [cmd for cmd in all_calls if cmd[0] == "run_clair3.sh"]

        assert minimap2_calls, "minimap2 was not called"
        minimap2_cmd = minimap2_calls[0]
        x_idx = minimap2_cmd.index("-x")
        assert minimap2_cmd[x_idx + 1] == "lr:hq"

        assert clair3_calls, "run_clair3.sh was not called"
        assert any("--platform=ont" in cmd for cmd in clair3_calls)


def test_same_length_uses_read_phase_selected_vcf(tmp_path):
    selected = tmp_path / "phased.vcf.gz"
    evidence = {"status": "phased", "method": "whatshap"}
    variants = [
        {"chrom": "c", "pos": p, "ref": "A", "alt": "C", "genotype": "1|0", "phase_set": "2"}
        for p in (2, 8)
    ]
    alleles = {
        "allele_1": {"contig_name": "c", "cluster_contigs": ["c"]},
        "allele_2": {
            "contig_name": "c",
            "cluster_contigs": ["c"],
            "candidate_duplicate_of": "allele_1",
        },
    }
    with (
        patch("muc_one_span.calling._extract_and_remap_reads", return_value=tmp_path / "reads.bam"),
        patch("muc_one_span.calling.run_clair3", return_value=tmp_path / "raw.vcf.gz"),
        patch("muc_one_span.calling.filter_vcf", return_value=tmp_path / "filtered.vcf.gz"),
        patch("muc_one_span.calling.phase_same_length_reads", return_value=(selected, evidence)),
        patch("muc_one_span.calling.parse_vcf_genotypes", return_value=variants) as parse,
    ):
        result = disambiguate_same_length_alleles(
            tmp_path / "bam", tmp_path / "ref", alleles, tmp_path, read_phase=True
        )
    assert parse.call_args.args[0] == selected
    assert result == {"allele_1": selected, "allele_2": selected}
    assert alleles["allele_1"]["read_phasing"] == evidence
    assert alleles["allele_2"]["read_phasing"] == evidence
    assert "candidate_duplicate_of" not in alleles["allele_2"]


def test_read_phase_is_not_promoted_by_default(tmp_path):
    alleles = {"allele_1": {"contig_name": "c", "cluster_contigs": ["c"]}}
    with (
        patch("muc_one_span.calling._extract_and_remap_reads", return_value=tmp_path / "bam"),
        patch("muc_one_span.calling.run_clair3", return_value=tmp_path / "raw"),
        patch("muc_one_span.calling.filter_vcf", return_value=tmp_path / "filtered"),
        patch("muc_one_span.calling.parse_vcf_genotypes", return_value=[]),
        patch("muc_one_span.calling.phase_same_length_reads") as phase,
    ):
        disambiguate_same_length_alleles(tmp_path / "bam", tmp_path / "ref", alleles, tmp_path)
    phase.assert_not_called()
    assert alleles["allele_1"]["read_phasing"]["status"] == "experimental_disabled"


def test_disambiguate_same_length_alleles_haplotagged_split(tmp_path):
    alleles = {
        "allele_1": {"contig_name": "c", "cluster_contigs": ["c"], "length": 50},
        "allele_2": {
            "contig_name": "c",
            "cluster_contigs": ["c"],
            "length": 50,
            "candidate_duplicate_of": "allele_1",
        },
    }
    evidence = {"status": "phased", "output_phase_status": "phased"}
    vcf1 = tmp_path / "hp1.vcf.gz"
    vcf2 = tmp_path / "hp2.vcf.gz"
    with (
        patch("muc_one_span.calling._extract_and_remap_reads", return_value=tmp_path / "reads.bam"),
        patch(
            "muc_one_span.calling.run_clair3",
            side_effect=[tmp_path / "raw.vcf", tmp_path / "r1.vcf", tmp_path / "r2.vcf"],
        ),
        patch(
            "muc_one_span.calling.filter_vcf",
            side_effect=[tmp_path / "m_filt.vcf", vcf1, vcf2],
        ),
        patch(
            "muc_one_span.calling.phase_same_length_reads",
            return_value=(tmp_path / "phased.vcf", evidence),
        ),
        patch(
            "muc_one_span.calling.haplotag_and_split_reads",
            return_value=(tmp_path / "hp1.bam", tmp_path / "hp2.bam", 25, 20),
        ),
        patch("muc_one_span.calling.parse_vcf_genotypes", return_value=[]),
    ):
        result = disambiguate_same_length_alleles(
            tmp_path / "bam", tmp_path / "ref", alleles, tmp_path, read_phase=True
        )
    assert result == {"allele_1": vcf1, "allele_2": vcf2}
    assert alleles["allele_1"]["reads"] == 25
    assert alleles["allele_2"]["reads"] == 20
    assert alleles["allele_1"]["independent_haplotype_evidence"] is True
    assert alleles["allele_2"]["independent_haplotype_evidence"] is True
    assert "candidate_duplicate_of" not in alleles["allele_2"]


def test_haploid_filter_wires_min_informative_ad() -> None:
    options, provenance = _haploid_filter(5.0, CallingSettings(haploid_min_informative_ad=7))
    assert options["haploid_min_informative_ad"] == 7
    assert provenance == {
        "min_qual": 4.0,
        "min_qual_source": "calling.haploid_min_qual",
        "haploid_majority": True,
    }
