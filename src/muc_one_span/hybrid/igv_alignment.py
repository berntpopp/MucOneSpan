"""Display-only alignment of each allele's assigned reads for the hybrid IGV report.

Each allele shows exactly the reads the hybrid engine assigned to it (its spanning
members and the partial reads assigned by edit-distance competition): those reads
are written to a per-allele FASTQ and aligned to that allele's display contig only.
Aligning every read against both contigs instead lets near-identical alleles swap
reads, so the view would no longer match the evidence behind the call.
"""

from __future__ import annotations

import shutil
import time
from pathlib import Path

from muc_one_span.evaluation.truth import fasta_records
from muc_one_span.hybrid.igv_tracks import REFERENCE_PREFIX
from muc_one_span.hybrid.reads_io import read_input
from muc_one_span.mapping import map_reads
from muc_one_span.tools import run_tool


def _remaining(deadline: float, stage: str) -> float:
    left = deadline - time.monotonic()
    if left <= 0:
        raise TimeoutError(f"IGV alignment timed out before {stage}")
    return left


def align_assigned_reads(
    input_path: Path,
    reference: Path,
    read_names: dict[str, list[str]],
    out_dir: Path,
    *,
    threads: int,
    preset: str,
    timeout: float,
    cram_reference: Path | None = None,
) -> Path:
    """Align each allele's assigned reads to its own contig; return the merged BAM.

    ``read_names`` maps an allele (``allele_1``) to read names; its contig in
    ``reference`` is ``hybrid_<allele>``. Writes ``out_dir/<allele>/`` intermediates
    and ``out_dir/mapping.bam`` (sorted, indexed), indexes ``reference`` (``.fai``) for
    IGV Desktop, and removes the per-allele intermediates once merged or on failure.
    """
    deadline = time.monotonic() + timeout
    contigs = fasta_records(reference)
    owners: dict[str, list[str]] = {}
    for allele in sorted(read_names):
        for name in dict.fromkeys(read_names[allele]):
            owners.setdefault(name, []).append(allele)
    try:
        handles = {}
        try:
            for allele in read_names:
                (out_dir / allele).mkdir(parents=True, exist_ok=True)
                handles[allele] = (out_dir / allele / "reads.fastq").open("w", encoding="utf-8")
            read_timeout = _remaining(deadline, "reading input")
            records = (
                read_input(input_path, timeout=read_timeout, reference=cram_reference)
                if cram_reference is not None
                else read_input(input_path, timeout=read_timeout)
            )
            for rec in records:
                target_alleles = owners.get(rec.name)
                if target_alleles:
                    record = f"@{rec.name}\n{rec.seq}\n+\n{rec.qual}\n"
                    for allele in target_alleles:
                        handles[allele].write(record)
        finally:
            for handle in handles.values():
                handle.close()
        bams = []
        for allele in sorted(read_names):
            reads = out_dir / allele / "reads.fastq"
            if not read_names[allele] or reads.stat().st_size == 0:
                continue
            contig = f"{REFERENCE_PREFIX}{allele}"
            single = out_dir / allele / "reference.fa"
            single.write_text(f">{contig}\n{contigs[contig]}\n", encoding="utf-8")
            bams.append(
                map_reads(
                    reads,
                    single,
                    out_dir / allele,
                    threads,
                    preset=preset,
                    timeout=_remaining(deadline, f"mapping {allele}"),
                )
            )
        if not bams:
            raise ValueError("IGV report: no assigned reads to display")
        merged = out_dir / "mapping.bam"
        run_tool(
            ["samtools", "merge", "-f", "-o", str(merged), *map(str, bams)],
            timeout=_remaining(deadline, "merging BAMs"),
        )
        run_tool(
            ["samtools", "index", str(merged)],
            timeout=_remaining(deadline, "indexing BAM"),
        )
        run_tool(
            ["samtools", "faidx", str(reference)],
            timeout=_remaining(deadline, "indexing reference"),
        )
        return merged
    finally:
        for allele in read_names:
            shutil.rmtree(out_dir / allele, ignore_errors=True)
