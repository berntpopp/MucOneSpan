"""Regression tests for Opus 5.6 adversarial review findings on core audit fixes."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest

from muc_one_span.calling import _extract_and_remap_reads, extract_allele_reads
from muc_one_span.classify import classify_sequence
from muc_one_span.config import apply_mutation, load_repeat_dictionary
from muc_one_span.hybrid.igv_gene import load_gene_model
from muc_one_span.hybrid.igv_tracks import GENE_TRACK, write_igv_inputs
from muc_one_span.report_assets import IGV_REPORT_LIBRARY_MARKER, REPORT_IGV_SIDECAR
from muc_one_span.report_igv import run_igv_report
from muc_one_span.vcf import haploid_genotype


def _rd():
    return load_repeat_dictionary()


# --- H1: dupA before short tail (< minimum_size) must keep dupA ---


@pytest.mark.parametrize("tail_len", [1, 10, 28, 29, 30, 42, 57, 59])
def test_dupa_before_short_tail_keeps_dupa_mutation(tail_len: int) -> None:
    rd = _rd()
    x = rd.repeats["X"]
    dupa = apply_mutation(x, rd.mutations["dupA"]["changes"])
    seq = x + dupa + x[:tail_len]

    result = classify_sequence(seq, rd)

    named = [m.get("mutation_name") for m in result["mutations_detected"] if m.get("mutation_name")]
    assert named == ["dupA"]
    assert result["repeats"][1]["type"] == "X:dupA"


@pytest.mark.parametrize("tail_len", [30, 42, 57])
def test_benign_pos1_g2a_in_partial_tail_not_miscalled_as_dupa(tail_len: int) -> None:
    rd = _rd()
    x = rd.repeats["X"]
    g2a_tail = ("A" + x[1:])[:tail_len]

    result = classify_sequence(x + x + g2a_tail, rd)

    assert "dupA" not in [m.get("mutation_name") for m in result["mutations_detected"]]
    assert result["repeats"][1]["type"] == "X"


# --- M1: multi-base indels after X/C count as 1 contiguous event each ---


def test_multibase_inframe_insertion_after_x_not_miscalled_as_dupa() -> None:
    rd = _rd()
    x = rd.repeats["X"]
    seq = x + "ATT" + x

    result = classify_sequence(seq, rd)

    assert result["repeats"][0]["type"] == "X"
    assert [m.get("mutation_name") for m in result["mutations_detected"]] == [None]
    assert result["mutations_detected"][0]["net_indel_bases"] == 3
    assert result["mutations_detected"][0]["frameshift"] is False
    assert result["reading_frame_shift"] == "in_frame"
    assert result["compound_frameshift_review"] is False


def test_four_bp_deletion_after_x_not_split_into_dupa_plus_delgccca() -> None:
    rd = _rd()
    x = rd.repeats["X"]
    # X[0:4] == "GCCC", X[4] == "A", so X + X[4:] starts with X:dupA + X:delGCCCA!
    seq = x + x[4:]

    result = classify_sequence(seq, rd)

    assert result["repeats"][0]["type"] == "X"
    assert len(result["mutations_detected"]) == 1
    assert result["mutations_detected"][0].get("mutation_name") is None
    assert result["mutations_detected"][0]["net_indel_bases"] == -4


def test_true_dupa_still_wins_over_canonical_after_contiguous_event_counting() -> None:
    rd = _rd()
    x = rd.repeats["X"]
    dupa = apply_mutation(x, rd.mutations["dupA"]["changes"])

    result = classify_sequence(x + dupa + x, rd)

    assert [m.get("mutation_name") for m in result["mutations_detected"]] == ["dupA"]


# --- L1: missing ALT AF must never emit 0/0 ---


@pytest.mark.parametrize(
    ("af_value", "expected"),
    [
        (".,0.1", None),
        ("0.1,.", None),
        (".,0.0", None),
        ("0.0,0.1", "0/0"),
        (".,0.85", "2/2"),
    ],
)
def test_haploid_genotype_missing_alt_af_never_emits_ref(
    af_value: str, expected: str | None
) -> None:
    assert haploid_genotype(["GT", "AF"], ["0/2", af_value]) == expected


# --- L2: extract_allele_reads receives remaining timeout budget ---


def test_extract_allele_reads_forwards_timeout_to_view_and_index(tmp_path: Path) -> None:
    seen_timeouts: list[float | None] = []

    def fake_run(cmd: list[str], *, timeout: float | None = None) -> str:
        seen_timeouts.append(timeout)
        return ""

    with patch("muc_one_span.calling.run_tool", side_effect=fake_run):
        extract_allele_reads(tmp_path / "in.bam", ["contig_51"], tmp_path / "out", timeout=45.0)

    assert len(seen_timeouts) == 2
    assert all(t is not None and 0 < t <= 45.0 for t in seen_timeouts)


def test_extract_and_remap_passes_timeout_into_extract_allele_reads(tmp_path: Path) -> None:
    seen_timeouts: list[float | None] = []

    def fake_extract(
        bam: Path,
        contigs: str | list[str],
        out_dir: Path,
        *,
        output_name: str = "allele_reads.bam",
        timeout: float | None = None,
    ) -> Path:
        seen_timeouts.append(timeout)
        out = out_dir / output_name
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(b"")
        return out

    with (
        patch("muc_one_span.calling.extract_allele_reads", side_effect=fake_extract),
        patch("muc_one_span.calling.run_tool", return_value=">contig_51\nACGT\n"),
        patch("muc_one_span.calling.run_tool_pipeline"),
    ):
        _extract_and_remap_reads(
            tmp_path / "in.bam",
            ["contig_51"],
            "contig_51",
            tmp_path / "ref.fa",
            tmp_path / "out",
            threads=1,
            timeout=75.0,
        )

    assert len(seen_timeouts) == 1
    assert seen_timeouts[0] is not None and 0 < seen_timeouts[0] <= 75.0


# --- L3: partial allele_reads.bam/.bai cleaned up on error/timeout ---


def test_extract_and_remap_unlinks_partial_bam_and_bai_on_failure(tmp_path: Path) -> None:
    out_dir = tmp_path / "out"
    partial_bam = out_dir / "allele_reads.bam"
    partial_bai = out_dir / "allele_reads.bam.bai"

    def fake_pipeline(cmds: list[list[str]], *, timeout: float, stdout=None) -> None:
        if any(cmd[:2] == ["samtools", "sort"] for cmd in cmds):
            partial_bam.write_bytes(b"truncated")
            partial_bai.write_bytes(b"stale")
            raise TimeoutError("remap timed out")

    with (
        patch("muc_one_span.calling.run_tool", return_value=">contig_51\nACGT\n"),
        patch("muc_one_span.calling.run_tool_pipeline", side_effect=fake_pipeline),
        pytest.raises(TimeoutError, match="remap timed out"),
    ):
        _extract_and_remap_reads(
            tmp_path / "in.bam",
            ["contig_51"],
            "contig_51",
            tmp_path / "ref.fa",
            out_dir,
            threads=1,
            timeout=30.0,
        )

    assert not partial_bam.exists()
    assert not partial_bai.exists()
    assert not (out_dir / "cluster_reads.fq").exists()


def test_extract_and_remap_unlinks_cluster_and_stale_bams_on_extract_failure(
    tmp_path: Path,
) -> None:
    out_dir = tmp_path / "out"
    out_dir.mkdir(parents=True, exist_ok=True)
    stale_bam = out_dir / "allele_reads.bam"
    stale_bai = out_dir / "allele_reads.bam.bai"
    stale_bam.write_bytes(b"stale")
    stale_bai.write_bytes(b"stale")
    partial_cluster = out_dir / "cluster_reads.bam"
    partial_cluster_csi = out_dir / "cluster_reads.bam.csi"

    def failing_extract(
        bam: Path,
        contigs: str | list[str],
        dest_dir: Path,
        *,
        output_name: str = "allele_reads.bam",
        timeout: float | None = None,
    ) -> Path:
        partial_cluster.write_bytes(b"partial")
        partial_cluster_csi.write_bytes(b"partial")
        raise TimeoutError("extract timed out")

    with (
        patch("muc_one_span.calling.extract_allele_reads", side_effect=failing_extract),
        pytest.raises(TimeoutError, match="extract timed out"),
    ):
        _extract_and_remap_reads(
            tmp_path / "in.bam",
            ["contig_51"],
            "contig_51",
            tmp_path / "ref.fa",
            out_dir,
            threads=1,
            timeout=30.0,
        )

    assert not partial_cluster.exists()
    assert not partial_cluster_csi.exists()
    assert not stale_bam.exists()
    assert not stale_bai.exists()


# --- L4: missing or duplicate preferredRowNames marker raises ValueError ---


@pytest.mark.parametrize(
    "marker_block",
    [
        "",
        "const preferredRowNames = [];\nconst preferredRowNames = [];\n",
    ],
)
def test_sidecar_missing_or_duplicate_preferred_rows_marker_raises(
    tmp_path: Path, marker_block: str
) -> None:
    bed = tmp_path / "locus.bed"
    bed.write_text("c\t0\t10\tL\n", encoding="utf-8")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">c\nACGTACGTAC\n", encoding="utf-8")
    out_html = tmp_path / "sidecar.html"

    fake_html = (
        f"<html><body><div id='container'></div></body>"
        f"<script>{IGV_REPORT_LIBRARY_MARKER}</script>\n"
        f"const tableJson = []\n"
        f"const sessionDictionary = {{}}\n"
        f"{marker_block}"
        f"</html>"
    )

    def fake_run(cmd: list[str]) -> str:
        out_html.write_text(fake_html, encoding="utf-8")
        return ""

    with (
        patch("muc_one_span.report_igv.run_tool", side_effect=fake_run),
        pytest.raises(ValueError, match="preferredRowNames marker"),
    ):
        run_igv_report(bed, fasta, out_html, report_igv=REPORT_IGV_SIDECAR)


# --- Nit: skip registering gene track when clipping leaves genes empty ---


def test_write_igv_inputs_omits_gene_track_when_clipping_leaves_no_blocks(tmp_path: Path) -> None:
    rd = _rd()
    empty_flank_rd = replace(rd, flanking_left="", flanking_right="")
    files = write_igv_inputs(
        tmp_path,
        {"allele_1": ""},
        {"allele_1": {"structure": "", "repeats": [], "mutations_detected": []}},
        empty_flank_rd,
        (0, 0),
        gene=load_gene_model(),
    )
    track_names = [name for name, _ in files.tracks]
    assert GENE_TRACK not in track_names
    assert (tmp_path / "genes.bed").read_text(encoding="utf-8") == ""
