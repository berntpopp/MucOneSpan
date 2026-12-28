"""The ``run`` command: full pipeline execution (moved from ``cli.py``)."""

from __future__ import annotations

import click

from muc_one_span.cli_settings import current_configuration_path, current_settings
from muc_one_span.run_status import record_run_status
from muc_one_span.settings import DEFAULT_SETTINGS


@click.command()
@click.option(
    "--input",
    "-i",
    "input_path",
    required=True,
    type=click.Path(),
    help="Input FASTQ, BAM, or CRAM file.",
)
@click.option(
    "--output-dir",
    "-o",
    type=click.Path(),
    default="results",
    help="Output directory.",
)
@click.option(
    "--reference",
    "-r",
    type=click.Path(),
    default=None,
    help="Reference FASTA (defaults to bundled ladder; also used for CRAM decoding in hybrid mode).",
)
@click.option(
    "--clair3-model",
    type=str,
    default=DEFAULT_SETTINGS.run.clair3_model,
    help="Path to Clair3 model (ladder engine only).",
)
@click.option(
    "--threads", "-t", type=int, default=DEFAULT_SETTINGS.run.threads, help="Number of threads."
)
@click.option(
    "--min-coverage",
    type=int,
    default=DEFAULT_SETTINGS.run.min_coverage,
    help="Minimum read coverage.",
)
@click.option(
    "--min-qual",
    type=float,
    default=DEFAULT_SETTINGS.run.min_qual,
    help=(
        "Minimum VCF QUAL (default 5.0; ladder engine only); "
        "see calling.haploid_min_qual for length-split calls."
    ),
)
@click.option(
    "--report/--no-report",
    default=False,
    help="Generate HTML report (requires jinja2: pip install muc_one_span[report]).",
)
@click.option(
    "--report-igv",
    type=click.Choice(["embedded", "sidecar", "off"], case_sensitive=False),
    default="off",
    help="IGV alignment browser mode in HTML report (default: off).",
)
@click.option(
    "--igv-session/--no-igv-session",
    default=None,
    help=(
        "Keep igv/ in the output: aligned-allele BAM, display reference, MUC1 gene, "
        "repeat-unit and mutation tracks, and igv_session.xml for IGV Desktop "
        "(hybrid engine; default: off)."
    ),
)
@click.option(
    "--platform",
    type=click.Choice(["hifi", "ont"], case_sensitive=False),
    default=DEFAULT_SETTINGS.run.platform,
    help="Sequencing platform (default: hifi).",
)
@click.option(
    "--mapping-timeout",
    type=float,
    default=DEFAULT_SETTINGS.run.mapping_timeout,
    help="Total mapping/remapping timeout in seconds (finite and positive; default 3600).",
)
@click.option(
    "--minimap2-preset",
    type=str,
    default=None,
    help="minimap2 -x preset (ladder engine only; auto-selected from --platform if not set).",
)
@click.option(
    "--engine",
    type=click.Choice(["ladder", "hybrid"]),
    default=DEFAULT_SETTINGS.run.engine,
    help=(
        "Allele reconstruction engine (default: hybrid). The ladder engine is "
        "deprecated and will be removed in a future release."
    ),
)
@click.option(
    "--assay",
    type=click.Choice(["amplicon", "genomic"]),
    default=DEFAULT_SETTINGS.run.assay,
    help=(
        "Library type (default: amplicon). 'amplicon' applies primer masking "
        "around flanking SNPs (rs4072037) and PCR-artifact relaxations; "
        "'genomic' evaluates full flanks, disables PCR-only relaxations, and "
        "flags diploid coverage skew."
    ),
)
@record_run_status
def run(
    input_path: str,
    output_dir: str,
    reference: str | None,
    clair3_model: str,
    threads: int,
    min_coverage: int,
    min_qual: float,
    report: bool,
    report_igv: str,
    igv_session: bool | None,
    platform: str,
    minimap2_preset: str | None,
    mapping_timeout: float = DEFAULT_SETTINGS.run.mapping_timeout,
    engine: str = DEFAULT_SETTINGS.run.engine,
    assay: str = DEFAULT_SETTINGS.run.assay,
) -> None:
    """Run the full MucOneSpan pipeline."""
    from muc_one_span.pipeline import execute_pipeline

    execute_pipeline(
        input_path,
        output_dir,
        reference,
        clair3_model,
        threads,
        min_coverage,
        min_qual,
        report,
        platform,
        minimap2_preset,
        report_igv=report_igv,
        igv_session=igv_session,
        mapping_timeout=mapping_timeout,
        settings=current_settings(),
        configuration=current_configuration_path(),
        engine=engine,
        assay=assay,
    )
