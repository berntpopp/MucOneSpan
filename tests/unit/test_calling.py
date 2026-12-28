"""Mocked unit tests for calling BAM extraction, remapping, and Clair3 invocation."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

from muc_one_span.calling import (
    _extract_and_remap_reads,
    extract_allele_reads,
    run_clair3,
)


class TestExtractAlleleReads:
    """Tests for extract_allele_reads."""

    @patch("muc_one_span.calling.run_tool")
    def test_single_contig_string(self, mock_run_tool, tmp_path):
        """Accepts a single contig name as a string and calls samtools view."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "mapping.bam"
        bam.touch()

        extract_allele_reads(bam, "contig_51", tmp_path / "out")

        view_call = mock_run_tool.call_args_list[0][0][0]
        assert view_call[:2] == ["samtools", "view"]
        assert "contig_51" in view_call

    @patch("muc_one_span.calling.run_tool")
    def test_list_of_contigs(self, mock_run_tool, tmp_path):
        """Accepts a list of contig names and passes them all to samtools view."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        contigs = ["contig_50", "contig_51", "contig_52"]

        extract_allele_reads(bam, contigs, tmp_path / "out")

        view_call = mock_run_tool.call_args_list[0][0][0]
        for c in contigs:
            assert c in view_call

    @patch("muc_one_span.calling.run_tool")
    def test_returns_allele_bam_path(self, mock_run_tool, tmp_path):
        """Returns path to allele_reads.bam inside output dir."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        out_dir = tmp_path / "out"

        result = extract_allele_reads(bam, "contig_51", out_dir)

        assert result == out_dir / "allele_reads.bam"

    @patch("muc_one_span.calling.run_tool")
    def test_indexes_result_bam(self, mock_run_tool, tmp_path):
        """samtools index is called on the output BAM."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        out_dir = tmp_path / "out"

        extract_allele_reads(bam, "contig_51", out_dir)

        index_call = mock_run_tool.call_args_list[1][0][0]
        assert index_call[:2] == ["samtools", "index"]

    @patch("muc_one_span.calling.run_tool")
    def test_creates_output_dir(self, mock_run_tool, tmp_path):
        """Creates the output directory if it does not exist."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        out_dir = tmp_path / "nested" / "out"

        assert not out_dir.exists()
        extract_allele_reads(bam, "contig_51", out_dir)
        assert out_dir.exists()


class TestRunClair3:
    """Tests for run_clair3."""

    @patch("muc_one_span.calling.run_tool")
    def test_configured_sample_name_is_forwarded(self, mock_run_tool, tmp_path):
        from muc_one_span.settings import CallingSettings

        run_clair3(
            tmp_path / "reads.bam",
            tmp_path / "ref.fa",
            tmp_path / "out",
            settings=CallingSettings(sample_name="configured_sample"),
        )
        assert "--sample_name=configured_sample" in mock_run_tool.call_args.args[0]

    @patch("muc_one_span.calling.run_tool")
    def test_builds_correct_command(self, mock_run_tool, tmp_path):
        """run_clair3 passes required flags to run_clair3.sh."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "allele.bam"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "clair3"

        run_clair3(bam, ref, out_dir, platform="hifi", threads=4)

        cmd = mock_run_tool.call_args[0][0]
        assert cmd[0] == "run_clair3.sh"
        assert f"--bam_fn={bam}" in cmd
        assert f"--ref_fn={ref}" in cmd
        assert "--include_all_ctgs" in cmd
        assert "--platform=hifi" in cmd
        assert "--threads=4" in cmd

    @patch("muc_one_span.calling.run_tool")
    def test_model_path_appended_when_given(self, mock_run_tool, tmp_path):
        """--model_path flag is added when model_path is non-empty."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "allele.bam"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "clair3"

        run_clair3(bam, ref, out_dir, model_path="/models/hifi")

        cmd = mock_run_tool.call_args[0][0]
        assert "--model_path=/models/hifi" in cmd

    @patch("muc_one_span.calling.run_tool")
    def test_model_path_omitted_when_empty(self, mock_run_tool, tmp_path):
        """--model_path is not added when model_path is empty string."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "allele.bam"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "clair3"

        run_clair3(bam, ref, out_dir, model_path="")

        cmd = mock_run_tool.call_args[0][0]
        assert not any(a.startswith("--model_path") for a in cmd)

    @patch("muc_one_span.calling.run_tool")
    def test_returns_vcf_path(self, mock_run_tool, tmp_path):
        """run_clair3 returns path to merge_output.vcf.gz."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "allele.bam"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "clair3"

        result = run_clair3(bam, ref, out_dir)

        assert result == out_dir / "merge_output.vcf.gz"

    @patch("muc_one_span.calling.run_tool")
    def test_creates_output_dir(self, mock_run_tool, tmp_path):
        """run_clair3 creates the output directory if it does not exist."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "allele.bam"
        ref = tmp_path / "ref.fa"
        out_dir = tmp_path / "clair3" / "nested"

        assert not out_dir.exists()
        run_clair3(bam, ref, out_dir)
        assert out_dir.exists()


class TestExtractAndRemapReads:
    """Tests for the private _extract_and_remap_reads helper."""

    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_remaps_to_peak_contig(self, mock_run_tool, mock_pipeline, tmp_path):
        """Remapping streams fastq and minimap2 | samtools sort via run_tool_pipeline."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()

        _extract_and_remap_reads(
            bam,
            ["contig_50", "contig_51", "contig_52"],
            "contig_51",
            ref,
            tmp_path / "out",
            threads=2,
        )

        pipeline_cmds = [c.args[0] for c in mock_pipeline.call_args_list]
        assert any(cmds[0][:2] == ["samtools", "fastq"] for cmds in pipeline_cmds)
        remap_pipe = next(
            cmds for cmds in pipeline_cmds if len(cmds) == 2 and cmds[0][0] == "minimap2"
        )
        assert remap_pipe[1][:2] == ["samtools", "sort"]

    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_creates_contig_fasta_for_reference(self, mock_run_tool, mock_pipeline, tmp_path):
        """faidx is called to extract the peak contig as a mini-reference."""
        mock_run_tool.return_value = ">contig_51\nACGT\n"
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()
        out_dir = tmp_path / "out"

        _extract_and_remap_reads(bam, ["contig_51"], "contig_51", ref, out_dir, threads=1)

        faidx_calls = [
            c[0][0] for c in mock_run_tool.call_args_list if c[0][0][:2] == ["samtools", "faidx"]
        ]
        contig_faidx = [c for c in faidx_calls if "contig_51" in c]
        assert contig_faidx

    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_preset_passed_to_minimap2(self, mock_run_tool, mock_pipeline, tmp_path):
        """When preset='lr:hq' is given, minimap2 is called with -x lr:hq."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()

        _extract_and_remap_reads(
            bam,
            ["contig_51"],
            "contig_51",
            ref,
            tmp_path / "out",
            threads=2,
            preset="lr:hq",
        )

        minimap2_calls = [
            cmd
            for call in mock_pipeline.call_args_list
            for cmd in call.args[0]
            if cmd[0] == "minimap2"
        ]
        assert minimap2_calls, "minimap2 was not called"
        minimap2_cmd = minimap2_calls[0]
        x_idx = minimap2_cmd.index("-x")
        assert minimap2_cmd[x_idx + 1] == "lr:hq"

    @patch("muc_one_span.calling.run_tool_pipeline")
    @patch("muc_one_span.calling.run_tool")
    def test_preset_defaults_to_map_hifi(self, mock_run_tool, mock_pipeline, tmp_path):
        """When preset is not given, minimap2 is called with -x map-hifi."""
        mock_run_tool.return_value = ""
        bam = tmp_path / "mapping.bam"
        bam.touch()
        ref = tmp_path / "ref.fa"
        ref.touch()

        _extract_and_remap_reads(
            bam,
            ["contig_51"],
            "contig_51",
            ref,
            tmp_path / "out",
            threads=2,
        )

        minimap2_calls = [
            cmd
            for call in mock_pipeline.call_args_list
            for cmd in call.args[0]
            if cmd[0] == "minimap2"
        ]
        assert minimap2_calls, "minimap2 was not called"
        minimap2_cmd = minimap2_calls[0]
        x_idx = minimap2_cmd.index("-x")
        assert minimap2_cmd[x_idx + 1] == "map-hifi"


def test_cluster_and_remapped_bams_use_distinct_paths(tmp_path: Path) -> None:
    """The ladder-cluster subset never occupies allele_reads.bam and is removed."""
    out_dir = tmp_path / "out"

    def fake_run_tool(cmd: list[str], **_kwargs) -> str:
        if cmd[:2] == ["samtools", "view"]:
            Path(cmd[cmd.index("-o") + 1]).write_bytes(b"bam")
        if cmd[:2] == ["samtools", "index"]:
            Path(cmd[2] + ".bai").write_bytes(b"bai")
        return ""

    def fake_pipeline(cmds: list[list[str]], **_kwargs) -> None:
        for cmd in cmds:
            if cmd[:2] == ["samtools", "sort"]:
                Path(cmd[cmd.index("-o") + 1]).write_bytes(b"bam")

    with (
        patch("muc_one_span.calling.run_tool", side_effect=fake_run_tool) as run,
        patch("muc_one_span.calling.run_tool_pipeline", side_effect=fake_pipeline) as pipe,
    ):
        result = _extract_and_remap_reads(
            tmp_path / "mapping.bam",
            ["contig_50", "contig_51"],
            "contig_51",
            tmp_path / "ref.fa",
            out_dir,
            threads=1,
        )
    calls = [c.args[0] for c in run.call_args_list]
    pipe_cmds = [cmd for c in pipe.call_args_list for cmd in c.args[0]]
    view = next(c for c in calls if c[:2] == ["samtools", "view"])
    fastq = next(c for c in pipe_cmds if c[:2] == ["samtools", "fastq"])
    sort = next(c for c in pipe_cmds if c[:2] == ["samtools", "sort"])
    assert view[view.index("-o") + 1] == str(out_dir / "cluster_reads.bam")
    assert fastq[-1] == str(out_dir / "cluster_reads.bam")
    assert sort[sort.index("-o") + 1] == str(out_dir / "allele_reads.bam") == str(result)
    assert not (out_dir / "cluster_reads.bam").exists()
    assert not (out_dir / "cluster_reads.bam.bai").exists()
    assert (out_dir / "allele_reads.bam.bai").exists()
