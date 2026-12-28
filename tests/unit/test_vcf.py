"""Unit tests for vcf module (filter_vcf, parse_vcf_genotypes, parse_vcf_variants)."""

from __future__ import annotations

from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from muc_one_span.vcf import filter_vcf, parse_vcf_genotypes, parse_vcf_variants


class TestFilterVcf:
    """Tests for filter_vcf."""

    @patch("muc_one_span.vcf.run_tool")
    def test_calls_bcftools_norm_then_view_then_index(self, mock_run_tool, tmp_path):
        """filter_vcf runs bcftools norm, bcftools view, then bcftools index."""
        mock_run_tool.return_value = ""
        vcf = tmp_path / "raw.vcf.gz"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "filtered"

        filter_vcf(vcf, ref, out_dir)

        calls = mock_run_tool.call_args_list
        assert calls[0][0][0][:2] == ["bcftools", "norm"]
        assert calls[1][0][0][:2] == ["bcftools", "view"]
        assert calls[2][0][0][:2] == ["bcftools", "index"]

    @patch("muc_one_span.vcf.run_tool")
    def test_norm_uses_reference(self, mock_run_tool, tmp_path):
        """bcftools norm -f flag receives the reference path."""
        mock_run_tool.return_value = ""
        vcf = tmp_path / "raw.vcf.gz"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "filtered"

        filter_vcf(vcf, ref, out_dir)

        norm_cmd = mock_run_tool.call_args_list[0][0][0]
        assert "-f" in norm_cmd
        ref_idx = norm_cmd.index("-f")
        assert norm_cmd[ref_idx + 1] == str(ref)

    @patch("muc_one_span.vcf.run_tool")
    def test_view_filters_pass(self, mock_run_tool, tmp_path):
        """bcftools view uses -f PASS to keep only passing variants."""
        mock_run_tool.return_value = ""
        vcf = tmp_path / "raw.vcf.gz"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "filtered"

        filter_vcf(vcf, ref, out_dir)

        view_cmd = mock_run_tool.call_args_list[1][0][0]
        assert "-f" in view_cmd
        f_idx = view_cmd.index("-f")
        assert view_cmd[f_idx + 1] == "PASS"

    @patch("muc_one_span.vcf.run_tool")
    def test_returns_variants_vcf_path(self, mock_run_tool, tmp_path):
        """filter_vcf returns path to variants.vcf.gz."""
        mock_run_tool.return_value = ""
        vcf = tmp_path / "raw.vcf.gz"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "filtered"

        result = filter_vcf(vcf, ref, out_dir)

        assert result == out_dir / "variants.vcf.gz"


class TestFilterVcfEmptyVcf:
    """Tests for filter_vcf handling empty VCFs (issue #8)."""

    @patch("muc_one_span.vcf.run_tool")
    def test_empty_vcf_skips_quality_filter(self, mock_run_tool, tmp_path):
        """Empty VCF (no records) skips -i filter to avoid INFO/DP crash."""
        # bcftools norm returns empty output, then bcftools view should NOT
        # include -i filter since there are no records to filter
        norm_vcf = tmp_path / "normalized.vcf.gz"

        def side_effect(cmd):
            # After norm runs, create the normalized file with header only
            if cmd[:2] == ["bcftools", "norm"]:
                norm_vcf.write_bytes(b"")  # empty file
            return ""

        mock_run_tool.side_effect = side_effect
        vcf = tmp_path / "input.vcf.gz"
        vcf.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()

        filter_vcf(vcf, ref, tmp_path, min_qual=15.0, min_dp=5)

        # bcftools view should NOT have -i flag (empty VCF)
        view_calls = [
            c[0][0] for c in mock_run_tool.call_args_list if c[0][0][:2] == ["bcftools", "view"]
        ]
        assert len(view_calls) == 1
        assert "-i" not in view_calls[0]

    @patch("muc_one_span.vcf.run_tool")
    def test_nonempty_vcf_uses_qual_only_filter(self, mock_run_tool, tmp_path):
        """Non-empty VCF uses QUAL filter only (no INFO/DP which may not exist)."""
        norm_vcf = tmp_path / "normalized.vcf.gz"

        def side_effect(cmd):
            if cmd[:2] == ["bcftools", "norm"]:
                # Write a non-empty file to simulate records
                norm_vcf.write_bytes(b"\x00" * 100)
            return ""

        mock_run_tool.side_effect = side_effect
        vcf = tmp_path / "input.vcf.gz"
        vcf.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()

        filter_vcf(vcf, ref, tmp_path, min_qual=15.0, min_dp=5)

        view_calls = [
            c[0][0] for c in mock_run_tool.call_args_list if c[0][0][:2] == ["bcftools", "view"]
        ]
        assert len(view_calls) == 1
        view_cmd = view_calls[0]
        assert "-i" in view_cmd
        i_idx = view_cmd.index("-i")
        expr = view_cmd[i_idx + 1]
        assert "QUAL" in expr
        # Should NOT reference INFO/DP (may not exist in Clair3 output)
        assert "INFO/DP" not in expr


class TestFilterVcfQuality:
    """Tests for VCF quality filter parameters."""

    @patch("muc_one_span.vcf.run_tool")
    def test_filter_vcf_includes_quality_expression(self, mock_run_tool, tmp_path):
        """filter_vcf passes QUAL filter to bcftools view for non-empty VCFs."""
        norm_vcf = tmp_path / "normalized.vcf.gz"

        def side_effect(cmd):
            if cmd[:2] == ["bcftools", "norm"]:
                norm_vcf.write_bytes(b"\x00" * 100)  # non-empty
            return ""

        mock_run_tool.side_effect = side_effect
        vcf = tmp_path / "input.vcf.gz"
        vcf.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()

        filter_vcf(vcf, ref, tmp_path, min_qual=15.0, min_dp=5)

        # Find the bcftools view call
        view_calls = [
            c[0][0] for c in mock_run_tool.call_args_list if c[0][0][:2] == ["bcftools", "view"]
        ]
        assert len(view_calls) == 1
        view_cmd = view_calls[0]
        assert "-i" in view_cmd
        i_idx = view_cmd.index("-i")
        expr = view_cmd[i_idx + 1]
        assert "QUAL" in expr

    @patch("muc_one_span.vcf.run_tool", return_value="")
    def test_filter_vcf_default_params(self, mock_run_tool, tmp_path):
        """filter_vcf works with default parameters (backward compatible)."""
        vcf = tmp_path / "input.vcf.gz"
        vcf.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()

        # Should not raise with no extra args
        filter_vcf(vcf, ref, tmp_path)


@pytest.mark.parametrize("parser", [parse_vcf_genotypes, parse_vcf_variants])
def test_query_error_is_not_an_empty_call(parser):
    with (
        patch("muc_one_span.vcf.run_tool", side_effect=RuntimeError("query failed")),
        pytest.raises(RuntimeError, match="query failed"),
    ):
        parser(Path("fake.vcf"))


@pytest.mark.parametrize("parser", [parse_vcf_genotypes, parse_vcf_variants])
def test_retains_variant_identity_missing_quality_and_phase(parser):
    with patch(
        "muc_one_span.vcf.run_tool", side_effect=["SAMPLE\n", "chr1\t2\tA\tC,G\t.\t1|2\t17\n"]
    ):
        assert parser(Path("fake.vcf")) == [
            {
                "chrom": "chr1",
                "pos": 2,
                "ref": "A",
                "alt": "C,G",
                "qual": None,
                "genotype": "1|2",
                "phase_set": "17",
                "sample": "SAMPLE",
            }
        ]


@pytest.mark.parametrize(
    "record",
    [
        "bad",
        "c\t0\tA\tC\t3\t0/1\t.",
        "c\t2\tA\tC\tnan\t0/1\t.",
        "c\t2\tA\tC\t3\t0/x\t.",
        "c\t2\tA\tC\t3\t0/2\t.",
    ],
)
def test_malformed_query_fails_visibly(record):
    with (
        patch("muc_one_span.vcf.run_tool", side_effect=["SAMPLE\n", record]),
        pytest.raises(ValueError),
    ):
        parse_vcf_variants(Path("fake.vcf"))


def test_successful_empty_vcf_retains_empty_result():
    with patch("muc_one_span.vcf.run_tool", side_effect=["SAMPLE\n", ""]):
        assert parse_vcf_variants(Path("fake.vcf")) == []


def test_multiple_samples_require_selection():
    with (
        patch("muc_one_span.vcf.run_tool", return_value="A\nB\n"),
        pytest.raises(ValueError, match="sample"),
    ):
        parse_vcf_variants(Path("fake.vcf"))


def test_explicit_sample_is_selected():
    with patch("muc_one_span.vcf.run_tool", side_effect=["A\nB\n", ""]) as run:
        assert parse_vcf_variants(Path("fake.vcf"), sample="B") == []
        assert run.call_args.args[0][-3:] == ["-s", "B", "fake.vcf"]


def test_filter_vcf_haploid_majority(tmp_path):
    vcf = tmp_path / "input.vcf.gz"
    vcf.touch()
    ref = tmp_path / "ref.fa"
    ref.touch()
    out_dir = tmp_path / "out"

    vcf_content = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        "contig_1\t10\t.\tC\tG\t15.0\tPASS\t.\tGT:AF\t0/1:0.8\n"
        "contig_1\t20\t.\tA\tT\t12.0\tPASS\t.\tGT:AF\t0/1:0.1\n"
        "contig_1\t30\t.\tG\tC\t14.0\tPASS\t.\tGT:AF\t0/1:0.35\n"
    )

    written_lines: list[str] = []

    def side_effect(cmd):
        if cmd[0] == "bcftools" and cmd[1] == "norm":
            (out_dir / "normalized.vcf.gz").write_bytes(b"data")
            return ""
        if cmd[0] == "bcftools" and cmd[1] == "view" and str(cmd[-1]).endswith("normalized.vcf.gz"):
            (out_dir / "variants.vcf.gz").write_bytes(b"data")
            return ""
        if cmd[0] == "bcftools" and cmd[1] == "view" and str(cmd[-1]).endswith("variants.vcf.gz"):
            return vcf_content
        if cmd[0] == "bcftools" and cmd[1] == "view" and str(cmd[-1]).endswith("mod_haploid.vcf"):
            mod_file = Path(cmd[-1])
            written_lines.extend(mod_file.read_text().splitlines())
            (out_dir / "variants.vcf.gz").touch()
            return ""
        return ""

    with patch("muc_one_span.vcf.run_tool", side_effect=side_effect):
        filter_vcf(vcf, ref, out_dir, min_qual=5.0, haploid_majority=True)

    assert any("0/1:0.8" not in line and "1/1:0.8" in line for line in written_lines)
    assert any("0/1:0.1" not in line and "0/0:0.1" in line for line in written_lines)
    assert any("0/1:0.35" in line for line in written_lines)


# Public PRJEB92208 record shapes (cohort-v3 Clair3 output, ladder coordinates).
MP4_DUPC = "contig_71\t3432\t.\tG\tGC\t29.93\tPASS\tF\tGT:GQ:DP:AD:AF\t0/1:29:614:192,275:0.4479"
MP3_DUPC = "contig_35\t912\t.\tG\tGC\t21.05\tPASS\tF\tGT:GQ:DP:AD:AF\t0/1:21:18273:8780,5105:0.2794"


def _haploid_rewrite(tmp_path: Path, records: list[str], **kwargs: float) -> list[str]:
    """Run filter_vcf's haploid rewrite on literal records and return the data lines."""
    vcf = tmp_path / "input.vcf.gz"
    vcf.touch()
    ref = tmp_path / "ref.fa"
    ref.touch()
    out_dir = tmp_path / "out"
    content = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        + "".join(record + "\n" for record in records)
    )
    written: list[str] = []

    def side_effect(cmd: list[str]) -> str:
        if cmd[1] == "norm":
            (out_dir / "normalized.vcf.gz").write_bytes(b"data")
        elif cmd[1] == "view" and str(cmd[-1]).endswith("normalized.vcf.gz"):
            (out_dir / "variants.vcf.gz").write_bytes(b"data")
        elif cmd[1] == "view" and str(cmd[-1]).endswith("variants.vcf.gz"):
            return content
        elif cmd[1] == "view" and str(cmd[-1]).endswith("mod_haploid.vcf"):
            written.extend(Path(cmd[-1]).read_text().splitlines())
            (out_dir / "variants.vcf.gz").touch()
        return ""

    with patch("muc_one_span.vcf.run_tool", side_effect=side_effect):
        filter_vcf(vcf, ref, out_dir, min_qual=5.0, haploid_majority=True, **kwargs)
    data = [line for line in written if not line.startswith("#")]
    return data or list(records)


def _genotype(line: str) -> str:
    return line.split("\t")[9].split(":")[0]


def test_haploid_rule_uses_allele_specific_depth_fraction(tmp_path: Path) -> None:
    """MP4 dupC: AF is 0.448 (ALT/DP) but AD gives 275/467 = 0.589, so ALT."""
    assert [_genotype(line) for line in _haploid_rewrite(tmp_path, [MP4_DUPC])] == ["1/1"]


def test_ambiguous_ad_fraction_keeps_heterozygous_genotype(tmp_path: Path) -> None:
    """MP3 dupC: 5105/13885 = 0.368 lies in the ambiguous band and stays 0/1."""
    assert [_genotype(line) for line in _haploid_rewrite(tmp_path, [MP3_DUPC])] == ["0/1"]


def test_low_ad_fraction_becomes_reference(tmp_path: Path) -> None:
    record = "contig_1\t10\t.\tC\tCC\t12.0\tPASS\t.\tGT:AD:AF\t0/1:90,10:0.1"
    assert [_genotype(line) for line in _haploid_rewrite(tmp_path, [record])] == ["0/0"]


def test_multiallelic_ad_selects_supported_alt(tmp_path: Path) -> None:
    record = "contig_1\t10\t.\tC\tCC,CCC\t20.0\tPASS\t.\tGT:AD:AF\t1/2:10,20,70:0.2,0.7"
    assert [_genotype(line) for line in _haploid_rewrite(tmp_path, [record])] == ["2/2"]


def test_af_is_fallback_when_ad_is_missing_or_zero(tmp_path: Path) -> None:
    records = [
        "contig_1\t10\t.\tC\tG\t15.0\tPASS\t.\tGT:AD:AF\t0/1:0,0:0.8",
        "contig_1\t20\t.\tA\tT\t15.0\tPASS\t.\tGT:AD:AF\t0/1:.:0.1",
    ]
    assert [_genotype(line) for line in _haploid_rewrite(tmp_path, records)] == ["1/1", "0/0"]


def test_haploid_fraction_cutoffs_are_configurable(tmp_path: Path) -> None:
    lines = _haploid_rewrite(
        tmp_path, [MP3_DUPC], haploid_alt_fraction=0.35, haploid_ref_fraction=0.1
    )
    assert [_genotype(line) for line in lines] == ["1/1"]


def _qual_filter(tmp_path: Path, **kwargs: Any) -> str:
    """Return the -i expression of the bcftools view call for a non-empty VCF."""

    def side_effect(cmd: list[str]) -> str:
        if cmd[:2] == ["bcftools", "norm"]:
            (tmp_path / "normalized.vcf.gz").write_bytes(b"\x00" * 100)
        return ""

    with patch("muc_one_span.vcf.run_tool", side_effect=side_effect) as run:
        filter_vcf(tmp_path / "input.vcf.gz", tmp_path / "ref.fa", tmp_path, **kwargs)
    view = next(c.args[0] for c in run.call_args_list if c.args[0][:2] == ["bcftools", "view"])
    return view[view.index("-i") + 1]


def test_haploid_rewrite_does_not_silently_lower_min_qual(tmp_path: Path) -> None:
    assert _qual_filter(tmp_path, min_qual=5.0, haploid_majority=True) == "QUAL>=5.0"


def test_haploid_min_qual_applies_without_genotype_rewrite(tmp_path: Path) -> None:
    kwargs = {"min_qual": 5.0, "haploid_majority": False, "haploid_min_qual": 4.0}
    assert _qual_filter(tmp_path, **kwargs) == "QUAL>=4.0"


def _haploid_rewrite_lines(
    tmp_path: Path,
    records: list[str],
    *,
    extra_headers: list[str] = (),
    **kwargs: Any,
) -> list[str]:
    """Run filter_vcf's haploid rewrite and return all rewritten VCF lines."""
    vcf = tmp_path / "input.vcf.gz"
    vcf.touch()
    ref = tmp_path / "ref.fa"
    ref.touch()
    out_dir = tmp_path / "out"
    header = ["##fileformat=VCFv4.2", *extra_headers]
    header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE")
    content = "\n".join([*header, *records]) + "\n"
    written: list[str] = []

    def side_effect(cmd: list[str]) -> str:
        if cmd[1] == "norm":
            (out_dir / "normalized.vcf.gz").write_bytes(b"data")
        elif cmd[1] == "view" and str(cmd[-1]).endswith("normalized.vcf.gz"):
            (out_dir / "variants.vcf.gz").write_bytes(b"data")
        elif cmd[1] == "view" and str(cmd[-1]).endswith("variants.vcf.gz"):
            return content
        elif cmd[1] == "view" and str(cmd[-1]).endswith("mod_haploid.vcf"):
            written.extend(Path(cmd[-1]).read_text().splitlines())
            (out_dir / "variants.vcf.gz").touch()
        return ""

    with patch("muc_one_span.vcf.run_tool", side_effect=side_effect):
        filter_vcf(vcf, ref, out_dir, min_qual=5.0, haploid_majority=True, **kwargs)
    return written or content.splitlines()


def test_haploid_genotype_enforces_min_informative_ad_and_rejects_negative_ad() -> None:
    from muc_one_span.vcf import haploid_genotype

    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "1,2", "0.67"]) == "1/1"
    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "3,0", "0.0"]) == "0/0"
    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "2,1", "0.33"]) is None
    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "1,1", "0.5"]) is None
    assert haploid_genotype(["GT", "AD", "AF"], ["1/1", "0,2", "1.0"]) is None
    assert (
        haploid_genotype(["GT", "AD", "AF"], ["0/1", "0,2", "1.0"], min_informative_ad=2) == "1/1"
    )
    assert haploid_genotype(["GT", "AD"], ["0/1", "-1,5"]) is None
    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "-1,5", "0.8"]) is None
    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "5,-1", "0.2"]) is None


@pytest.mark.parametrize("bad_ad", [0, -1, True, 1.5])
def test_haploid_min_informative_ad_rejects_invalid_thresholds(tmp_path: Path, bad_ad: Any) -> None:
    from muc_one_span.vcf import haploid_genotype

    with pytest.raises(ValueError, match="min_informative_ad"):
        haploid_genotype(["GT", "AD"], ["0/1", "1,2"], min_informative_ad=bad_ad)
    with pytest.raises(ValueError, match="haploid_min_informative_ad"):
        filter_vcf(
            tmp_path / "in.vcf.gz",
            tmp_path / "ref.fa",
            tmp_path / "out",
            haploid_min_informative_ad=bad_ad,
        )


def test_low_informative_ad_emits_missing_gt_and_low_support_filter(tmp_path: Path) -> None:
    records = [
        "contig_1\t10\t.\tC\tG\t15.0\tPASS\t.\tGT:AD:AF\t0/1:1,1:0.5",
        "contig_1\t20\t.\tA\tAC\t20.0\tPASS\t.\tGT:AD:AF\t1/1:0,2:1.0",
        "contig_1\t30\t.\tG\tT\t18.0\tPASS\t.\tGT:AD:AF\t0/1:2,0:0.0",
        "contig_1\t40\t.\tT\tC\t25.0\tPASS\t.\tGT:AD:AF\t0/1:1,2:0.67",
    ]
    lines = _haploid_rewrite_lines(tmp_path, records)
    headers = [line for line in lines if line.startswith("#")]
    data = [line.split("\t") for line in lines if not line.startswith("#")]

    low_support_headers = [h for h in headers if h.startswith("##FILTER=<ID=LowSupport")]
    assert len(low_support_headers) == 1
    assert headers[-1].startswith("#CHROM\t")
    assert headers.index(low_support_headers[0]) < len(headers) - 1

    assert (data[0][6], data[0][9].split(":")[0]) == ("LowSupport", "./.")
    assert (data[1][6], data[1][9].split(":")[0]) == ("LowSupport", "./.")
    assert (data[2][6], data[2][9].split(":")[0]) == ("LowSupport", "./.")
    assert (data[3][6], data[3][9].split(":")[0]) == ("PASS", "1/1")


def test_negative_ad_and_zero_ad_without_af_flag_low_support(tmp_path: Path) -> None:
    records = [
        "contig_1\t10\t.\tC\tG\t15.0\tPASS\t.\tGT:AD:AF\t1/1:-1,5:1.0",
        "contig_1\t20\t.\tA\tG\t15.0\tPASS\t.\tGT:AD\t0/1:0,0",
    ]
    lines = _haploid_rewrite_lines(tmp_path, records)
    data = [line.split("\t") for line in lines if not line.startswith("#")]
    assert [(fields[6], fields[9].split(":")[0]) for fields in data] == [
        ("LowSupport", "./."),
        ("LowSupport", "./."),
    ]


def test_low_support_header_not_duplicated_and_phased_calls_untouched(tmp_path: Path) -> None:
    existing_header = '##FILTER=<ID=LowSupport,Description="Already present">'
    records = [
        "contig_1\t10\t.\tC\tG\t15.0\tPASS\t.\tGT:AD:AF\t0/1:1,1:0.5",
        "contig_1\t20\t.\tA\tG\t15.0\tPASS\t.\tGT:AD:AF\t0|1:1,1:0.5",
        "contig_1\t30\t.\tG\tA\t25.0\tPASS\t.\tGT:AD:AF\t0|1:1,10:0.9",
    ]
    lines = _haploid_rewrite_lines(tmp_path, records, extra_headers=[existing_header])
    headers = [line for line in lines if line.startswith("##FILTER=<ID=LowSupport")]
    data = [line.split("\t") for line in lines if not line.startswith("#")]
    assert headers == [existing_header]
    assert (data[0][6], data[0][9].split(":")[0]) == ("LowSupport", "./.")
    assert (data[1][6], data[1][9].split(":")[0]) == ("PASS", "0|1")
    assert (data[2][6], data[2][9].split(":")[0]) == ("PASS", "0|1")


def test_configurable_haploid_min_informative_ad_threshold(tmp_path: Path) -> None:
    records = [
        "contig_1\t10\t.\tC\tG\t15.0\tPASS\t.\tGT:AD:AF\t0/1:1,3:0.75",
        "contig_1\t20\t.\tA\tG\t15.0\tPASS\t.\tGT:AD:AF\t0/1:1,4:0.8",
    ]
    lines = _haploid_rewrite_lines(tmp_path, records, haploid_min_informative_ad=5)
    data = [line.split("\t") for line in lines if not line.startswith("#")]
    assert (data[0][6], data[0][9].split(":")[0]) == ("LowSupport", "./.")
    assert (data[1][6], data[1][9].split(":")[0]) == ("PASS", "1/1")


def test_malformed_ad_falls_back_to_af_and_existing_filter_is_preserved(tmp_path: Path) -> None:
    from muc_one_span.vcf import haploid_genotype

    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "5", "0.8"]) == "1/1"
    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "bad", "0.1"]) == "0/0"
    assert haploid_genotype(["GT", "AD", "AF"], ["0/1", "bad", "bad"]) is None
    assert haploid_genotype(["GT", "AD"], ["0/1"]) is None

    records = ["contig_1\t10\t.\tC\tG\t15.0\tSiteWarn\t.\tGT:AD:AF\t0/1:1,1:0.5"]
    lines = _haploid_rewrite_lines(tmp_path, records)
    data = [line.split("\t") for line in lines if not line.startswith("#")]
    assert (data[0][6], data[0][9].split(":")[0]) == ("SiteWarn;LowSupport", "./.")


def test_monoploid_absent_malformed_and_multiallelic_low_support_calls(tmp_path: Path) -> None:
    records = [
        "contig_1\t10\t.\tC\tG\t15.0\tPASS\t.\tGT:AD:AF\t1:1,1:0.5",
        "contig_1\t20\t.\tA\tG\t15.0\tPASS\t.\tGT:DP\t1:10",
        "contig_1\t30\t.\tG\tT\t15.0\tPASS\t.\tGT:AD:AF\t1/1:.:.",
        "contig_1\t40\t.\tT\tC\t15.0\tPASS\t.\tGT:AD\t1/1:bad",
        "contig_1\t50\t.\tC\tG,T\t15.0\tPASS\t.\tGT:AD:AF\t1/2:0,1,1:0.5,0.5",
    ]
    lines = _haploid_rewrite_lines(tmp_path, records)
    data = [line.split("\t") for line in lines if not line.startswith("#")]
    assert [(fields[6], fields[9].split(":")[0]) for fields in data] == [
        ("LowSupport", "./."),
        ("LowSupport", "./."),
        ("LowSupport", "./."),
        ("LowSupport", "./."),
        ("LowSupport", "./."),
    ]
