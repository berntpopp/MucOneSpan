"""FASTQ record-order invariance (determinism), hybrid HTML report, and uppercase I/O regressions."""

from __future__ import annotations

import gzip
import random
from pathlib import Path
from unittest.mock import patch

import pytest

from muc_one_span.hybrid.engine import reconstruct_alleles
from muc_one_span.hybrid.reads_io import read_input
from muc_one_span.hybrid.spans import ReadRecord
from muc_one_span.report import generate_report
from muc_one_span.settings import DEFAULT_SETTINGS
from tests.unit.hybrid import synth


def _write_fastq(path: Path, reads: list[ReadRecord]) -> Path:
    path.write_text("".join(f"@{r.name}\n{r.seq}\n+\n{r.qual}\n" for r in reads))
    return path


def _reconstruct_fingerprint(tmp_path: Path, label: str, reads: list[ReadRecord]) -> tuple:
    out = tmp_path / label
    out.mkdir()
    fq = _write_fastq(out / "reads.fastq", reads)
    res = reconstruct_alleles(fq, out, synth.RD, DEFAULT_SETTINGS)
    seqs = {k: p.read_text() for k, p in sorted(res.consensus_paths.items())}
    return seqs, res.alleles, res.block


def test_reconstruct_alleles_is_invariant_to_fastq_shuffle_two_peak(tmp_path: Path) -> None:
    """Shuffling FASTQ record order must produce identical consensus, alleles, and hybrid block."""
    allele_a = synth.allele(["X"] * 25)
    allele_b = synth.allele(["X"] * 14 + [synth.dupc()] + ["X"] * 30)
    reads = (
        synth.reads(allele_a, 150, err=0.02, seed=11)
        + synth.reads(allele_b, 80, err=0.02, seed=12)
        + [ReadRecord("frag_a", allele_a[200:1400], "I" * 1200)]
        + [ReadRecord("frag_b", allele_b[200:1500], "I" * 1300)]
    )
    baseline = _reconstruct_fingerprint(tmp_path, "orig", reads)
    for perm_seed in (1, 7, 42):
        shuffled = list(reads)
        random.Random(perm_seed).shuffle(shuffled)
        got = _reconstruct_fingerprint(tmp_path, f"perm_{perm_seed}", shuffled)
        assert got == baseline


def test_reconstruct_alleles_is_invariant_to_fastq_shuffle_equal_length(tmp_path: Path) -> None:
    """Equal-length heterozygote phasing and allele ordering are invariant to FASTQ order."""
    allele_a = synth.allele(["X"] * 10 + ["A"] + ["X"] * 10 + ["B"] + ["X"] * 8)
    allele_b = synth.allele(["X"] * 30)
    reads = synth.reads(allele_a, 60, err=0.02, seed=21) + synth.reads(
        allele_b, 60, err=0.02, seed=22
    )
    baseline = _reconstruct_fingerprint(tmp_path, "eq_orig", reads)
    shuffled = list(reads)
    random.Random(99).shuffle(shuffled)
    assert _reconstruct_fingerprint(tmp_path, "eq_shuf", shuffled) == baseline


def test_hybrid_html_report_renders_read_support_coloring_and_extracted_js(tmp_path: Path) -> None:
    """Hybrid mutations render read_support badges/LLR (never 'Unsupported'/'N/A') and colors."""
    summary = {
        "alleles": {
            "allele_1": {"length": 11, "canonical_repeats": 2, "reads": 200, "engine": "hybrid"},
            "allele_2": {"length": 11, "canonical_repeats": 2, "reads": 180, "engine": "hybrid"},
        },
        "classifications": {
            "allele_1": {
                "structure": "1 2 3 4p 5C X A X:dupC 6 7 8 9",
                "mutations": [
                    {
                        "repeat_index": 8,
                        "closest_type": "X",
                        "mutation_name": "dupC",
                        "frameshift": True,
                        "template_match": True,
                        "vcf_support": False,
                        "vcf_support_status": "not_applicable_read_consensus",
                        "read_support": {
                            "kind": "homopolymer",
                            "status": "supported",
                            "n": 200,
                            "alt": 185,
                            "ref": 10,
                            "other": 5,
                            "alt_frac": 0.925,
                            "llr": 412.3,
                        },
                    },
                    {
                        "repeat_index": 7,
                        "closest_type": "A",
                        "mutation_name": "insC_pos23",
                        "frameshift": True,
                        "template_match": True,
                        "vcf_support": False,
                        "vcf_support_status": "not_applicable_read_consensus",
                        "read_support": {
                            "kind": "competition",
                            "status": "discordant",
                            "n": 100,
                            "alt": 60,
                            "ref": 35,
                            "other": 5,
                            "alt_frac": 0.6,
                        },
                    },
                ],
            },
            "allele_2": {"structure": "1 2 3 4 5 X B 6 7 8 9", "mutations": []},
        },
    }
    igv_ctx = {
        "mode": "embedded",
        "has_igv": True,
        "igv_content": '<div id="tableSelectorDiv"></div><div id="igvDiv"></div>',
        "sidecar_path": None,
        "table_json": '{"headers":["id","locus"],"rows":[["0","MUC1"]]}',
        "session_dictionary": '{"0":"data:application/json,{}"}',
        "preferred_rows": ["MUC1"],
    }
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">allele_1\nACGT\n")
    with (
        patch("muc_one_span.report_igv.build_igv_context", return_value=igv_ctx),
        patch("muc_one_span.report.igv_payload", return_value="PAYLOAD"),
        patch("muc_one_span.report.igv_provenance", return_value="embedded"),
    ):
        html = generate_report(
            summary,
            tmp_path / "report.html",
            sample_name="hybrid_test",
            report_igv="embedded",
            fasta_path=fasta,
        ).read_text(encoding="utf-8")
    assert ">Unsupported<" not in html
    assert ">Supported<" in html
    assert "LLR 412.3 (185/200)" in html
    assert ">Discordant<" in html
    assert "60/100 (60.0%)" in html
    # Repeat coloring: 4p/5C are pre, X is canonical, A/B are variant.
    assert 'data-tip="#4 4p (pre)"' in html
    assert 'data-tip="#5 5C (pre)"' in html
    assert 'data-tip="#6 X (canonical)"' in html
    assert 'data-tip="#7 A (variant)"' in html
    assert 'data-tip="#7 B (variant)"' in html
    # Extracted report_igv.js is included cleanly inside embedded IGV script.
    assert "function initTable()" in html
    assert "function initialRowIndex()" in html


@pytest.mark.parametrize("filename", ["READS.FASTQ.GZ", "READS.FQ.GZ"])
def test_read_input_handles_uppercase_gzip_and_bam_extensions(
    tmp_path: Path, filename: str
) -> None:
    record = "@r1\nACGT\n+\nIIII\n"
    gz = tmp_path / filename
    with gzip.open(gz, "wt", encoding="utf-8") as handle:
        handle.write(record)
    assert list(read_input(gz)) == [ReadRecord("r1", "ACGT", "IIII")]

    bam = tmp_path / "SAMPLE.BAM"
    bam.write_bytes(b"")
    with patch("muc_one_span.tools.run_tool_iter", return_value=iter(record.splitlines())) as tool:
        got = list(read_input(bam, timeout=5.0))
    assert got == [ReadRecord("r1", "ACGT", "IIII")]
    tool.assert_called_once_with(
        ["samtools", "fastq", "-T", "dx,qs", "-F", "0x900", str(bam)], timeout=5.0
    )
