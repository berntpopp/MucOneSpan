"""Focused regression tests for core audit fixes across classification, VCF, IGV, and CLI."""

from __future__ import annotations

import base64
import gzip
import io
import json
import os
import stat
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import pytest
from click.testing import CliRunner

import muc_one_span.classify as classify_mod
from muc_one_span.calling import (
    _extract_and_remap_reads,
    call_variants_per_allele,
    disambiguate_same_length_alleles,
)
from muc_one_span.classify import classify_sequence
from muc_one_span.cli import main as cli_main
from muc_one_span.clinical_data import fetch_inventory
from muc_one_span.config import apply_mutation, load_repeat_dictionary
from muc_one_span.hybrid.igv_gene import gene_bed_line, load_gene_model, parse_region
from muc_one_span.hybrid.igv_tracks import write_igv_inputs
from muc_one_span.muc1_fs import analyze_exon2_frameshift
from muc_one_span.nomenclature import _load_bundled_repeat_dict, enrich_mutation_record
from muc_one_span.report import generate_report
from muc_one_span.report_assets import (
    IGV_REPORT_LIBRARY_MARKER,
    IGV_REPORT_TEMPLATE_PATH,
    REPORT_IGV_SIDECAR,
)
from muc_one_span.report_igv import run_igv_report
from muc_one_span.settings import load_settings
from muc_one_span.tools import check_tools, get_tool_versions
from muc_one_span.vcf import haploid_genotype


def _rd():
    return load_repeat_dictionary()


# --- 1. classify.py: X:dupA collision, non-unit_length advance, deferred characterize ---


def test_benign_g_to_a_snp_after_x_does_not_trigger_false_dupa() -> None:
    rd = _rd()
    x = rd.repeats["X"]
    snp_x = "A" + x[1:]  # benign 1-bp G>A substitution at position 1
    seq = "".join([rd.repeats["1"], x, snp_x, x, rd.repeats["9"]])

    result = classify_sequence(seq, rd)

    assert result["mutations_detected"] == []
    assert result["reading_frame_shift"] == "in_frame"
    assert result["muc1_fs"]["produces_muc1_fs"] is False
    assert result["repeats"][1]["type"] == "X"
    assert result["repeats"][2]["closest_match"] == "X"
    assert result["repeats"][2]["classification"] == "variant"


def test_benign_g_to_a_snp_after_c_does_not_trigger_false_c_dupa() -> None:
    rd = _rd()
    c_seq = rd.repeats["C"]
    x = rd.repeats["X"]
    snp_6 = "A" + rd.repeats["6"][1:]
    seq = "".join([x, c_seq, snp_6, rd.repeats["7"]])

    result = classify_sequence(seq, rd)

    assert result["mutations_detected"] == []
    assert result["repeats"][1]["type"] == "C"
    assert result["repeats"][2]["classification"] == "variant"


def test_real_dupc_plus_benign_g_to_a_snp_after_x_keeps_single_pathogenic_call() -> None:
    rd = _rd()
    x = rd.repeats["X"]
    dupc = apply_mutation(x, rd.mutations["dupC"]["changes"])
    snp_x = "A" + x[1:]
    units = [
        rd.repeats["1"],
        rd.repeats["2"],
        rd.repeats["3"],
        rd.repeats["4"],
        rd.repeats["5"],
        x,
        dupc,
        x,
        x,
        snp_x,
        x,
        rd.repeats["6"],
        rd.repeats["7"],
        rd.repeats["8"],
        rd.repeats["9"],
    ]

    result = classify_sequence("".join(units), rd)

    assert len(result["mutations_detected"]) == 1
    assert result["mutations_detected"][0]["mutation_name"] == "dupC"
    assert result["mutations_detected"][0]["produces_muc1_fs"] is True
    assert result["muc1_fs"]["cis_indel_count"] == 1
    assert result["compound_frameshift_review"] is False


def test_true_dupa_followed_by_x_or_snp_x_still_detected() -> None:
    rd = _rd()
    x = rd.repeats["X"]
    dupa = apply_mutation(x, rd.mutations["dupA"]["changes"])
    x_snp10 = x[:9] + ("T" if x[9] != "T" else "A") + x[10:]

    for downstream in (x, x_snp10):
        seq = "".join(
            [
                rd.repeats["1"],
                rd.repeats["2"],
                rd.repeats["3"],
                rd.repeats["4"],
                rd.repeats["5"],
                x,
                dupa,
                downstream,
                x,
                rd.repeats["6"],
                rd.repeats["7"],
                rd.repeats["8"],
                rd.repeats["9"],
            ]
        )
        result = classify_sequence(seq, rd)
        assert [m.get("mutation_name") for m in result["mutations_detected"]] == ["dupA"]
        assert result["muc1_fs"]["produces_muc1_fs"] is True

    # Single trailing dupA unit with no downstream repeat still matches dupA
    solo = classify_sequence(dupa, rd)
    assert [m.get("mutation_name") for m in solo["mutations_detected"]] == ["dupA"]


def test_non_unit_length_standard_repeat_advances_by_actual_length() -> None:
    rd = _rd()
    x = rd.repeats["X"]
    custom_z = x[:30] + "TTG" + x[30:]  # 63 bp standard repeat in custom dict
    custom_repeats = {**rd.repeats, "Z": custom_z}
    custom_rd = replace(
        rd,
        repeats=custom_repeats,
        seq_to_id={**rd.seq_to_id, custom_z: "Z"},
    )

    result = classify_sequence(x + custom_z + x, custom_rd)

    assert result["structure"] == "X Z X"
    assert [(r["start"], r["end"]) for r in result["repeats"]] == [(0, 60), (60, 123), (123, 183)]
    assert result["mutations_detected"] == []


def test_phase2_defers_characterize_differences_until_winning_probe(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    rd = _rd()
    x = rd.repeats["X"]
    novel = x[:30] + "TT" + x[30:]  # 62 bp, triggers Phase 2 search over probe sizes
    calls = 0
    real_char = classify_mod.characterize_differences

    def counting_char(ref: str, query: str) -> list[dict]:
        nonlocal calls
        calls += 1
        return real_char(ref, query)

    monkeypatch.setattr(classify_mod, "characterize_differences", counting_char)
    result = classify_sequence(x + novel + x, rd)

    assert calls == 1
    assert len(result["mutations_detected"]) == 1
    assert result["mutations_detected"][0]["net_indel_bases"] == 2


# --- 2. muc1_fs.py: compound (+1, -1, +1) terminal frameshift origin ---


def test_muc1_fs_compound_plus1_minus1_plus1_resolves_terminal_origin() -> None:
    rd = _rd()
    x = rd.repeats["X"]
    dupc = apply_mutation(x, rd.mutations["dupC"]["changes"])
    del1 = x[:58] + x[59:]
    symbols = ["1", "2", "3", "4", "5", *(["X"] * 20), "6", "7", "8", "9"]
    seqs = [rd.repeats[s] for s in symbols]
    seqs[9] = dupc  # repeat 10 (+1 -> frame 1)
    seqs[14] = del1  # repeat 15 (-1 -> back to frame 0)
    seqs[19] = dupc  # repeat 20 (+1 -> terminal frame 1 to Exon-2 PTC)

    res = analyze_exon2_frameshift(
        "".join(seqs),
        rd.flanking_right,
        repeat_symbols=symbols,
        repeat_lengths=[len(s) for s in seqs],
        repeats_dict=rd.repeats,
    )
    assert res.reading_frame_shift == "+1_mod3"
    assert res.produces_muc1_fs is True
    assert res.frameshift_repeat_index == 20
    assert res.downstream_frameshifted_repeats == len(symbols) - 20


# --- 3. hybrid/igv_gene.py: BED12 clipping on short flanks ---


def test_gene_bed_line_clips_exons_and_cds_to_contig_bounds() -> None:
    rd = _rd()
    model = load_gene_model()
    vntr = parse_region(rd.vntr_region)
    allele_len = 2400
    left_bp, right_bp = 500, 500
    contig_len = left_bp + allele_len + right_bp

    line = gene_bed_line(model, vntr, left_bp, allele_len, "hybrid_allele_1", contig_len=contig_len)
    fields = line.rstrip("\n").split("\t")
    tx_start, tx_end = int(fields[1]), int(fields[2])
    thick_start, thick_end = int(fields[6]), int(fields[7])
    sizes = [int(v) for v in fields[10].rstrip(",").split(",")]
    starts = [int(v) for v in fields[11].rstrip(",").split(",")]

    assert 0 <= tx_start < tx_end <= contig_len
    assert tx_start <= thick_start <= thick_end <= tx_end
    assert starts[0] == 0
    assert tx_start + starts[-1] + sizes[-1] == tx_end
    assert all(s > 0 for s in sizes)
    assert len(sizes) < len(model.exons) - 1  # out-of-range terminal exons dropped
    assert gene_bed_line(model, vntr, left_bp, allele_len, "c", contig_len=0) == ""
    with pytest.raises(ValueError, match="contig_len"):
        gene_bed_line(model, vntr, left_bp, allele_len, "c", contig_len=-1)


def test_write_igv_inputs_clips_gene_bed_for_short_custom_flanks(tmp_path: Path) -> None:
    rd = _rd()
    short_rd = replace(
        rd, flanking_left=rd.flanking_left[-500:], flanking_right=rd.flanking_right[:500]
    )
    seq = "".join(
        rd.repeats[s] for s in ("1", "2", "3", "4", "5", *(["X"] * 10), "6", "7", "8", "9")
    )
    files = write_igv_inputs(
        tmp_path,
        {"allele_1": seq},
        {"allele_1": {"structure": "", "repeats": [], "mutations_detected": []}},
        short_rd,
        (500, 500),
        gene=load_gene_model(),
    )
    gene_line = (tmp_path / "genes.bed").read_text(encoding="utf-8").strip().split("\t")
    contig_len = files.contig_lengths["hybrid_allele_1"]
    assert 0 <= int(gene_line[1]) < int(gene_line[2]) <= contig_len


# --- 4. vcf.py: haploid_genotype multi-allelic AF indexing & bounds ---


@pytest.mark.parametrize(
    ("af_value", "expected"),
    [
        (".,0.85", "2/2"),
        (".,.,0.9", "3/3"),
        ("0.1,0.85", "2/2"),
        ("0.0", "0/0"),
        ("1.0", "1/1"),
        ("nan", None),
        ("inf", None),
        ("-inf", None),
        ("-0.5", None),
        ("1.5", None),
        ("nan,0.85", None),
        ("-0.1,0.85", None),
    ],
)
def test_haploid_genotype_af_indexing_and_range_validation(
    af_value: str, expected: str | None
) -> None:
    assert haploid_genotype(["GT", "AF"], ["0/2", af_value]) == expected


# --- 5. settings.py & config.py ---


def test_load_settings_resolves_relative_igv_gene_annotation(tmp_path: Path) -> None:
    cfg_dir = tmp_path / "nested"
    cfg_dir.mkdir()
    cfg_path = cfg_dir / "settings.json"
    cfg_path.write_text(
        json.dumps({"schema_version": 1, "hybrid": {"igv_gene_annotation": "models/gene.json"}}),
        encoding="utf-8",
    )
    loaded = load_settings(cfg_path)
    assert loaded.hybrid.igv_gene_annotation == str((cfg_dir / "models" / "gene.json").resolve())


def test_apply_mutation_raises_on_unknown_change_type() -> None:
    with pytest.raises(ValueError, match="Unknown mutation change type"):
        apply_mutation("ACGTACGT", [{"type": "invert", "start": 2, "end": 4}])


# --- 6. nomenclature.py: cached bundled dictionary & narrow exception ---


def test_enrich_mutation_record_caches_bundled_dictionary(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import muc_one_span.config as config_mod

    _load_bundled_repeat_dict.cache_clear()
    real_load = config_mod.load_repeat_dictionary
    calls = 0

    def spy_load(path: Path | None = None):
        nonlocal calls
        calls += 1
        return real_load(path)

    monkeypatch.setattr(config_mod, "load_repeat_dictionary", spy_load)
    try:
        m = {"mutation_name": "dupC", "closest_type": "X", "repeat_index": 7, "frameshift": True}
        first = enrich_mutation_record(m)
        second = enrich_mutation_record(m)
        assert first["canonical_name"] == second["canonical_name"] == "59dupC"
        assert calls == 1
    finally:
        _load_bundled_repeat_dict.cache_clear()


# --- 7. tools.py: cleaned PATH in check_tools & get_tool_versions ---


def test_check_tools_and_versions_ignore_venv_only_executables(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    venv_bin = tmp_path / ".venv" / "bin"
    venv_bin.mkdir(parents=True)
    fake_tool = venv_bin / "venv_only_bio_tool"
    fake_tool.write_text("#!/bin/sh\necho 1.0\n", encoding="utf-8")
    fake_tool.chmod(fake_tool.stat().st_mode | stat.S_IXUSR)

    monkeypatch.setenv("VIRTUAL_ENV", str(tmp_path / ".venv"))
    monkeypatch.setenv("PATH", f"{venv_bin}{os.pathsep}/usr/bin{os.pathsep}/bin")

    with pytest.raises(RuntimeError, match="venv_only_bio_tool"):
        check_tools(["venv_only_bio_tool"])
    assert get_tool_versions(["venv_only_bio_tool"]) == {"venv_only_bio_tool": "not found"}


# --- 8. clinical_data.py: study accession validation & URL encoding ---


class _FakeHttpResponse(io.BytesIO):
    def __enter__(self) -> _FakeHttpResponse:
        return self

    def __exit__(self, *args: object) -> None:
        self.close()


@pytest.mark.parametrize("bad", ["", "PRJEB92208&format=json", "../escape", "invalid study"])
def test_fetch_inventory_rejects_invalid_study_accession(bad: str) -> None:
    with pytest.raises(ValueError, match="invalid ENA study accession"):
        fetch_inventory(bad)


def test_fetch_inventory_encodes_valid_study_query(monkeypatch: pytest.MonkeyPatch) -> None:
    seen_urls: list[str] = []
    tsv = (
        "run_accession\tsample_accession\texperiment_accession\tsample_alias\t"
        "instrument_platform\tlibrary_strategy\tfastq_ftp\tfastq_bytes\tfastq_md5\n"
        "ERR1\tSAMEA1\tERX1\tHG001_PCR_MUC1\tOXFORD_NANOPORE\tAMPLICON\t"
        "ftp.example/ERR1.fq.gz\t10\t" + ("a" * 32) + "\n"
    )

    def fake_open(url: str, timeout: int) -> _FakeHttpResponse:
        seen_urls.append(url)
        return _FakeHttpResponse(tsv.encode("utf-8"))

    monkeypatch.setattr("muc_one_span.clinical_data.urllib.request.urlopen", fake_open)
    inv = fetch_inventory("PRJEB92208")
    assert inv["study_accession"] == "PRJEB92208"
    assert len(seen_urls) == 1
    assert "accession=PRJEB92208&result=read_run" in seen_urls[0]


# --- 9. report_igv.py & sidecar preferred_rows ---


def test_report_igv_malformed_vcf_error_mentions_gte_1_16_0(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">c\nACGT\n", encoding="utf-8")
    bed = tmp_path / "locus.bed"
    bed.write_text("c\t0\t4\tlocus\n", encoding="utf-8")
    vcf = tmp_path / "variants.vcf"
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"
    vcf.write_text(f"##fileformat=VCFv4.2\n{header}\nc\t2\t.\tA\tC\t60\tPASS\t.\tGT\t1/1\n")

    def uri(data: str) -> str:
        return "data:application/gzip;base64," + base64.b64encode(
            gzip.compress(data.encode("utf-8"))
        ).decode("ascii")

    def fake_report(cmd: list[str]) -> str:
        malformed = header + "c\t2\t.\tA\tC\t60\tPASS\t.\tGT\t1/1\n"
        session = {"tracks": [{"type": "variant", "name": "Variants", "url": uri(malformed)}]}
        html = (
            '<div id="container"></div></body>\nconst tableJson = {}\nconst sessionDictionary = '
            + json.dumps({"0": uri(json.dumps(session))})
            + "\n"
        )
        Path(cmd[cmd.index("--output") + 1]).write_text(html, encoding="utf-8")
        return ""

    with (
        patch("muc_one_span.report_igv.run_tool", side_effect=fake_report),
        pytest.raises(ValueError, match=r"igv-reports >= 1\.16\.0"),
    ):
        run_igv_report(bed, fasta, tmp_path / "igv.html", vcf_file=vcf, report_igv="embedded")


def test_sidecar_igv_report_wires_preferred_rows(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">contig_51\n" + "ACGT" * 50 + "\n", encoding="utf-8")
    summary = {
        "alleles": {"allele_1": {"length": 51, "reads": 10, "contig_name": "contig_51"}},
        "classifications": {"allele_1": {"structure": "1 2 3", "mutations": []}},
    }
    template_html = IGV_REPORT_TEMPLATE_PATH.read_text(encoding="utf-8")

    def fake_run_tool(cmd: list[str]) -> str:
        out_path = Path(cmd[cmd.index("--output") + 1])
        rendered = template_html.replace(
            '"@TABLE_JSON@"',
            '{"headers":["unique_id","Name"],"rows":[[0,"a"],[1,"mut_row"]]}',
        ).replace('"@SESSION_DICTIONARY@"', '{"0":"data:,","1":"data:,"}')
        out_path.write_text(rendered, encoding="utf-8")
        return ""

    with patch("muc_one_span.report_igv.run_tool", side_effect=fake_run_tool):
        generate_report(
            summary,
            tmp_path / "report.html",
            report_igv=REPORT_IGV_SIDECAR,
            fasta_path=fasta,
            igv_preferred_rows=["mut_row"],
        )

    sidecar = (tmp_path / "igv_report.html").read_text(encoding="utf-8")
    assert IGV_REPORT_LIBRARY_MARKER not in sidecar
    assert 'const preferredRowNames = ["mut_row"];' in sidecar
    assert "function initialRowIndex()" in sidecar


# --- 10. cli.py::alleles & calling.py ---


def test_cli_alleles_passes_custom_repeat_length_and_annotates_selection_qc(
    tmp_path: Path,
) -> None:
    rd = _rd()
    custom_repeats = {k: v + "ATG" for k, v in rd.repeats.items()}  # 63 bp units
    dict_path = tmp_path / "custom_repeats.json"
    dict_path.write_text(
        json.dumps(
            {
                "repeats": custom_repeats,
                "repeat_length_bp": 63,
                "pre_repeat_ids": rd.pre_repeat_ids,
                "after_repeat_ids": rd.after_repeat_ids,
                "canonical_repeat": rd.canonical_repeat,
                "flanking_hg38": {
                    "left": rd.flanking_left,
                    "right": rd.flanking_right,
                    "vntr_region": rd.vntr_region,
                },
                "source": "test",
            }
        ),
        encoding="utf-8",
    )
    cfg_path = tmp_path / "cfg.json"
    cfg_path.write_text(
        json.dumps({"schema_version": 1, "repeat_dictionary": str(dict_path)}),
        encoding="utf-8",
    )
    bam = tmp_path / "mapping.bam"
    bam.write_bytes(b"")
    out_dir = tmp_path / "out"
    seen_kwargs: dict[str, object] = {}

    def fake_detect(counts, min_cov, **kwargs):
        seen_kwargs.update(kwargs)
        return {
            "allele_1": {
                "length": 51,
                "reference_length": 51,
                "reads": 40,
                "primary_alignment_records": 40,
                "fit_metrics": {"contig_42": {"primary_alignment_records": 40}},
            }
        }

    runner = CliRunner()
    with (
        patch("muc_one_span.mapping.get_idxstats", return_value="contig_42\t3000\t40\t0\n"),
        patch("muc_one_span.alleles.detect_alleles", side_effect=fake_detect),
    ):
        res = runner.invoke(
            cli_main,
            ["--config", str(cfg_path), "alleles", "-i", str(bam), "-o", str(out_dir)],
        )

    assert res.exit_code == 0, res.output
    assert seen_kwargs["repeat_length_bp"] == 63
    saved = json.loads((out_dir / "alleles.json").read_text(encoding="utf-8"))
    assert saved["allele_1"]["selection_status"] == "resolved"
    assert saved["allele_1"]["depth_status"] == "adequate"


def test_call_variants_per_allele_passes_per_allele_threads_and_timeout(tmp_path: Path) -> None:
    alleles = {
        "homozygous": False,
        "same_length": False,
        "allele_1": {"length": 40, "contig_name": "contig_31", "cluster_contigs": ["contig_31"]},
        "allele_2": {"length": 70, "contig_name": "contig_61", "cluster_contigs": ["contig_61"]},
    }
    remap_calls: list[tuple[int, float]] = []

    def fake_remap(_bam, _contigs, _peak, _ref, _out, threads, *, preset, timeout):
        remap_calls.append((threads, timeout))
        return tmp_path / "allele_reads.bam"

    with (
        patch("muc_one_span.calling._extract_and_remap_reads", side_effect=fake_remap),
        patch("muc_one_span.calling.run_clair3", return_value=tmp_path / "raw.vcf.gz"),
        patch(
            "muc_one_span.calling.filter_vcf",
            side_effect=lambda vcf, ref, out_dir, **kw: out_dir / "variants.vcf.gz",
        ),
        patch("muc_one_span.calling.parse_vcf_genotypes", return_value=[]),
    ):
        call_variants_per_allele(
            tmp_path / "in.bam",
            tmp_path / "ref.fa",
            alleles,
            tmp_path / "out",
            threads=6,
            mapping_timeout=123.0,
        )

    assert remap_calls == [(3, 123.0), (3, 123.0)]


def test_haplotag_split_updates_depth_status_and_primary_records(tmp_path: Path) -> None:
    alleles = {
        "same_length": True,
        "allele_1": {
            "contig_name": "contig_60",
            "cluster_contigs": ["contig_60"],
            "length": 60,
            "reads": 80,
            "primary_alignment_records": 80,
            "depth_status": "adequate",
            "depth_threshold": 30,
            "depth_basis": "primary_alignment_records",
        },
    }
    evidence = {"status": "phased", "output_phase_status": "phased"}
    with (
        patch("muc_one_span.calling._extract_and_remap_reads", return_value=tmp_path / "m.bam"),
        patch("muc_one_span.calling.run_clair3", return_value=tmp_path / "raw.vcf.gz"),
        patch(
            "muc_one_span.calling.filter_vcf",
            side_effect=lambda vcf, ref, out_dir, **kw: out_dir / "variants.vcf.gz",
        ),
        patch(
            "muc_one_span.calling.phase_same_length_reads",
            side_effect=lambda vcf, *a, **kw: (vcf, evidence),
        ),
        patch(
            "muc_one_span.calling.haplotag_and_split_reads",
            return_value=(tmp_path / "hp1.bam", tmp_path / "hp2.bam", 45, 12),
        ),
        patch("muc_one_span.calling.parse_vcf_genotypes", return_value=[]),
    ):
        disambiguate_same_length_alleles(
            tmp_path / "in.bam",
            tmp_path / "ref.fa",
            alleles,
            tmp_path / "out",
            read_phase=True,
        )

    assert alleles["allele_1"]["primary_alignment_records"] == 45
    assert alleles["allele_1"]["depth_status"] == "adequate"
    assert alleles["allele_2"]["primary_alignment_records"] == 12
    assert alleles["allele_2"]["depth_status"] == "low"


def test_extract_and_remap_streams_pipeline_and_cleans_fastq_on_error(tmp_path: Path) -> None:
    out_dir = tmp_path / "out"
    pipeline_calls: list[tuple[list[list[str]], float, bool]] = []

    def fake_pipeline(cmds, *, timeout, stdout=None):
        pipeline_calls.append((cmds, timeout, stdout is not None))
        if len(pipeline_calls) == 2:
            raise RuntimeError("minimap2 failed")

    with (
        patch("muc_one_span.calling.run_tool", return_value=">contig_51\nACGT\n"),
        patch("muc_one_span.calling.run_tool_pipeline", side_effect=fake_pipeline),
        pytest.raises(RuntimeError, match="minimap2 failed"),
    ):
        _extract_and_remap_reads(
            tmp_path / "mapping.bam",
            ["contig_51"],
            "contig_51",
            tmp_path / "ref.fa",
            out_dir,
            threads=2,
            timeout=90.0,
        )

    assert pipeline_calls[0][0][0][:2] == ["samtools", "fastq"]
    assert pipeline_calls[0][2] is True
    assert pipeline_calls[1][0][0][0] == "minimap2"
    assert pipeline_calls[1][0][1][:2] == ["samtools", "sort"]
    assert 0 < pipeline_calls[1][1] <= 90.0
    assert not (out_dir / "remapped.sam").exists()
    assert not (out_dir / "cluster_reads.fq").exists()
