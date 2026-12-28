"""Unit tests for streaming FASTQ/BAM/CRAM input and SAM header tag parsing."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from muc_one_span.hybrid.reads_io import parse_fastq, read_input
from muc_one_span.hybrid.spans import ReadRecord


def test_parse_fastq_standard_and_blank_lines() -> None:
    lines = [
        "",
        "@read_1 extra_comment\n",
        "acgt\n",
        "+\n",
        "IIII\n",
        "   \n",
        "@read_2\n",
        "TGCA\n",
        "+read_2\n",
        "JJJJ\n",
    ]
    assert list(parse_fastq(lines)) == [
        ReadRecord("read_1", "ACGT", "IIII", is_duplex=False, mean_qs=None),
        ReadRecord("read_2", "TGCA", "JJJJ", is_duplex=False, mean_qs=None),
    ]


def test_parse_fastq_parses_duplex_and_qs_tags_tabs_and_spaces() -> None:
    lines = [
        "@r_tab\tRG:Z:flow1\tdx:i:1\tqs:f:32.75\n",
        "acgt\n",
        "+\n",
        "IIII\n",
        "@r_space dx:i:0 qs:i:28 ch=4\n",
        "tgca\n",
        "+\n",
        "HHHH\n",
        "@r_duplex_int qs:i:35 dx:i:1\n",
        "aaaa\n",
        "+\n",
        "KKKK\n",
    ]
    assert list(parse_fastq(lines)) == [
        ReadRecord("r_tab", "ACGT", "IIII", is_duplex=True, mean_qs=32.75),
        ReadRecord("r_space", "TGCA", "HHHH", is_duplex=False, mean_qs=28.0),
        ReadRecord("r_duplex_int", "AAAA", "KKKK", is_duplex=True, mean_qs=35.0),
    ]


@pytest.mark.parametrize(
    "tag",
    [
        "qs:f:notanumber",
        "qs:f:nan",
        "qs:f:inf",
        "qs:f:-inf",
        "qs:f:",
        "qs:i:notanint",
        "qs:i:3.5",
        "qs:i:",
    ],
)
def test_parse_fastq_bad_qs_tags_yield_none(tag: str) -> None:
    lines = [f"@r1\tdx:i:1\t{tag}\n", "ACGT\n", "+\n", "IIII\n"]
    records = list(parse_fastq(lines))
    assert records == [ReadRecord("r1", "ACGT", "IIII", is_duplex=True, mean_qs=None)]


def test_parse_fastq_empty_name_and_malformed_errors() -> None:
    assert list(parse_fastq(["@\n", "AC\n", "+\n", "II\n"])) == [ReadRecord("", "AC", "II")]
    with pytest.raises(ValueError, match="missing '\\+' separator"):
        list(parse_fastq(["@r1\n", "AC\n", "bad\n", "II\n"]))
    with pytest.raises(ValueError, match="sequence length 2 != quality length 3"):
        list(parse_fastq(["@r1\n", "AC\n", "+\n", "III\n"]))


@pytest.mark.parametrize("suffix", [".cram", ".CRAM", ".bam"])
def test_read_input_streams_bam_and_cram_with_dx_qs_tags(tmp_path: Path, suffix: str) -> None:
    aln = tmp_path / f"reads{suffix}"
    aln.write_bytes(b"")
    lines = iter(["@r1\tdx:i:1\tqs:f:29.5", "acgt", "+", "IIII"])
    with patch("muc_one_span.tools.run_tool_iter", return_value=lines) as tool:
        got = list(read_input(aln, timeout=12.0))
    assert got == [ReadRecord("r1", "ACGT", "IIII", is_duplex=True, mean_qs=29.5)]
    tool.assert_called_once_with(
        ["samtools", "fastq", "-T", "dx,qs", "-F", "0x900", str(aln)],
        timeout=12.0,
    )


def test_read_input_allows_disabling_tags(tmp_path: Path) -> None:
    cram = tmp_path / "reads.cram"
    cram.write_bytes(b"")
    with patch(
        "muc_one_span.tools.run_tool_iter", return_value=iter(["@r1", "ACGT", "+", "IIII"])
    ) as tool:
        got = list(read_input(cram, tags=None))
    assert got == [ReadRecord("r1", "ACGT", "IIII")]
    tool.assert_called_once_with(["samtools", "fastq", "-F", "0x900", str(cram)])


def test_read_input_passes_reference_for_cram_only(tmp_path: Path) -> None:
    ref = tmp_path / "hg38.fa"
    ref.write_text(">chr1\nACGT\n")
    cram = tmp_path / "reads.CRAM"
    cram.write_bytes(b"")
    with patch(
        "muc_one_span.tools.run_tool_iter", return_value=iter(["@r1", "ACGT", "+", "IIII"])
    ) as tool:
        assert list(read_input(cram, reference=ref)) == [ReadRecord("r1", "ACGT", "IIII")]
    tool.assert_called_once_with(
        ["samtools", "fastq", "--reference", str(ref), "-T", "dx,qs", "-F", "0x900", str(cram)]
    )

    bam = tmp_path / "reads.bam"
    bam.write_bytes(b"")
    with patch(
        "muc_one_span.tools.run_tool_iter", return_value=iter(["@r1", "ACGT", "+", "IIII"])
    ) as tool:
        assert list(read_input(bam, reference=ref)) == [ReadRecord("r1", "ACGT", "IIII")]
    tool.assert_called_once_with(["samtools", "fastq", "-T", "dx,qs", "-F", "0x900", str(bam)])
