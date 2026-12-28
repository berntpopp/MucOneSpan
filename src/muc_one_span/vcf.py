"""VCF parsing and filtering utilities for muconespan."""

from __future__ import annotations

import logging
import math
import re
from pathlib import Path
from typing import Any

from muc_one_span.settings import DEFAULT_SETTINGS, CallingSettings
from muc_one_span.tools import run_tool

logger = logging.getLogger(__name__)

_LOW_SUPPORT_FILTER = "LowSupport"
_LOW_SUPPORT_HEADER = (
    '##FILTER=<ID=LowSupport,Description="Total informative allele depth below haploid minimum">'
)


def _parse_ad(fmt: list[str], sample_fields: list[str]) -> tuple[str, list[int]]:
    """Classify FORMAT/AD as absent, malformed, negative, zero, or present."""
    if "AD" not in fmt:
        return "absent", []
    try:
        raw = sample_fields[fmt.index("AD")]
    except IndexError:
        return "absent", []
    if raw == ".":
        return "absent", []
    try:
        depths = [int(value) for value in raw.split(",")]
    except ValueError:
        return "malformed", []
    if any(depth < 0 for depth in depths):
        return "negative", []
    if len(depths) <= 1:
        return "malformed", []
    if sum(depths) == 0:
        return "zero", depths
    return "present", depths


def _parse_af(fmt: list[str], sample_fields: list[str]) -> tuple[list[tuple[int, float]], bool]:
    """Parse finite in-range [0, 1] FORMAT/AF ``(allele_idx, value)`` pairs.

    Preserves 1-based ALT allele indices across missing ``.`` entries, reports
    whether any ALT allele entry was missing, and rejects non-finite (NaN/inf)
    or out-of-range (< 0 or > 1) entries.
    """
    if "AF" not in fmt:
        return [], False
    try:
        raw = sample_fields[fmt.index("AF")]
    except IndexError:
        return [], False
    if not raw:
        return [], False
    pairs: list[tuple[int, float]] = []
    has_missing = False
    for allele_idx, token in enumerate(raw.split(","), start=1):
        if token == ".":
            has_missing = True
            continue
        try:
            value = float(token)
        except ValueError:
            return [], False
        if not math.isfinite(value) or not (0.0 <= value <= 1.0):
            return [], False
        pairs.append((allele_idx, value))
    return pairs, has_missing


def _append_low_support_filter(current: str) -> str:
    """Return FILTER string with LowSupport added cleanly."""
    if current in ("PASS", "."):
        return _LOW_SUPPORT_FILTER
    parts = [part for part in current.split(";") if part]
    if _LOW_SUPPORT_FILTER not in parts:
        parts.append(_LOW_SUPPORT_FILTER)
    return ";".join(parts)


def haploid_filter_options(
    min_qual: float, settings: CallingSettings
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Return length-partitioned VCF filter options and their explicit provenance.

    ``calling.haploid_min_qual`` (default 4.0) applies to haploid, length-partitioned
    calls; ``null`` makes them follow ``run.min_qual``/``--min-qual``. An explicit
    non-default ``--min-qual`` that is overridden is logged, never silently dropped.
    """
    if settings.haploid_min_qual is None:
        qual, source = float(min_qual), "run.min_qual"
    else:
        qual, source = float(settings.haploid_min_qual), "calling.haploid_min_qual"
        if min_qual != DEFAULT_SETTINGS.run.min_qual:
            logger.warning(
                "--min-qual %s is not applied to length-partitioned calls; "
                "calling.haploid_min_qual=%s is used. Set it to null to follow --min-qual.",
                min_qual,
                qual,
            )
    options = {
        "haploid_majority": settings.haploid_majority,
        "haploid_min_qual": qual,
        "haploid_alt_fraction": settings.haploid_alt_fraction,
        "haploid_ref_fraction": settings.haploid_ref_fraction,
        "haploid_min_informative_ad": settings.haploid_min_informative_ad,
    }
    provenance = {
        "min_qual": qual,
        "min_qual_source": source,
        "haploid_majority": settings.haploid_majority,
    }
    return options, provenance


def filter_vcf(
    vcf_path: Path,
    reference_path: Path,
    output_dir: Path,
    min_qual: float = 0.0,
    min_dp: int = 0,
    *,
    haploid_majority: bool = False,
    haploid_min_qual: float | None = None,
    haploid_alt_fraction: float = 0.5,
    haploid_ref_fraction: float = 0.2,
    haploid_min_informative_ad: int = 3,
) -> Path:
    """Normalize and filter a VCF file with bcftools.

    Runs ``bcftools norm -f <reference>`` followed by
    ``bcftools view -f PASS`` (with optional quality filters) and indexes
    the result. When ``haploid_majority=True``, genotypes on length-partitioned
    (haploid) alignments follow :func:`haploid_genotype`: ALT when the
    allele-specific AD fraction is >= ``haploid_alt_fraction``, REF when it is
    below ``haploid_ref_fraction``, otherwise the original genotype is kept.
    Unphased calls whose informative ``FORMAT/AD`` total is below
    ``haploid_min_informative_ad`` (or whose ``AD`` contains negative entries)
    are rewritten to ``./.`` with ``FILTER=LowSupport``.

    Args:
        vcf_path: Path to input VCF (may be gzipped).
        reference_path: Path to reference FASTA for left-normalisation.
        output_dir: Directory for output files.
        min_qual: Minimum QUAL score to keep a variant (0 = no filter).
        min_dp: Accepted for API compatibility but **not applied**.
            Clair3 HiFi places depth in FORMAT/DP (per-sample), not
            INFO/DP.  Filtering on INFO/DP would crash on Clair3 output.
            QUAL-only filtering is used instead since QUAL already
            integrates depth information.
        haploid_majority: If True, resolve genotypes on haploid alignments from AD fractions.
        haploid_min_qual: QUAL threshold for length-partitioned calls; None uses min_qual.
        haploid_alt_fraction: Allele-specific ALT fraction at or above which GT becomes ALT.
        haploid_ref_fraction: ALT fraction below which GT becomes 0/0.
        haploid_min_informative_ad: Minimum total informative AD required before
            emitting a haploid 1/1 or 0/0 call as PASS (default 3).

    Returns:
        Path to the filtered, indexed VCF (``variants.vcf.gz``).
    """
    if type(haploid_min_informative_ad) is not int or haploid_min_informative_ad < 1:
        raise ValueError("haploid_min_informative_ad must be an integer >= 1")

    output_dir.mkdir(parents=True, exist_ok=True)

    norm_vcf = output_dir / "normalized.vcf.gz"
    filtered = output_dir / "variants.vcf.gz"

    # Left-normalise indels against the reference
    run_tool(
        [
            "bcftools",
            "norm",
            "-f",
            str(reference_path),
            "-o",
            str(norm_vcf),
            "-O",
            "z",
            str(vcf_path),
        ]
    )

    # Skip quality filtering on empty VCFs (no records = no fields to filter).
    # Clair3 produces header-only VCFs for wild-type samples with no variants.
    # Note: a bgzipped header-only VCF may still have non-zero size; this
    # heuristic is conservative (may apply QUAL filter to header-only files,
    # which bcftools handles gracefully). A precise check would use
    # `bcftools view -H | wc -l` but adds an extra subprocess call.
    is_empty = not norm_vcf.exists() or norm_vcf.stat().st_size == 0

    # Build view command with PASS filter and optional quality filters
    view_cmd = [
        "bcftools",
        "view",
        "-f",
        "PASS",
    ]
    # Only add quality filter if VCF has records.
    # Use QUAL only — Clair3 HiFi uses FORMAT/DP not INFO/DP, and
    # QUAL already integrates depth/quality information.
    effective_qual = min_qual if haploid_min_qual is None else haploid_min_qual

    if not is_empty and effective_qual > 0:
        view_cmd.extend(["-i", f"QUAL>={effective_qual}"])

    view_cmd.extend(
        [
            "-o",
            str(filtered),
            "-O",
            "z",
            str(norm_vcf),
        ]
    )
    run_tool(view_cmd)

    if haploid_majority and not is_empty and filtered.exists():
        lines = run_tool(["bcftools", "view", str(filtered)]).splitlines()
        new_lines: list[str] = []
        modified = False
        added_low_support = False
        has_low_support_header = any(
            line.startswith("##FILTER=<ID=LowSupport,") or line == "##FILTER=<ID=LowSupport>"
            for line in lines
        )
        for line in lines:
            fields = line.split("\t")
            if not line.startswith("#") and len(fields) >= 10:
                fmt = fields[8].split(":")
                sample_fields = fields[9].split(":")
                if "GT" in fmt:
                    gt_idx = fmt.index("GT")
                    if gt_idx < len(sample_fields) and "|" not in sample_fields[gt_idx]:
                        ad_status, depths = _parse_ad(fmt, sample_fields)
                        af_values, _ = (
                            _parse_af(fmt, sample_fields)
                            if ad_status in ("absent", "malformed", "zero")
                            else ([], False)
                        )
                        low_support = (
                            ad_status == "negative"
                            or (ad_status == "present" and sum(depths) < haploid_min_informative_ad)
                            or (ad_status in ("absent", "malformed", "zero") and not af_values)
                        )
                        if low_support:
                            added_low_support = True
                            if sample_fields[gt_idx] != "./.":
                                sample_fields[gt_idx] = "./."
                                fields[9] = ":".join(sample_fields)
                                modified = True
                            updated_filter = _append_low_support_filter(fields[6])
                            if updated_filter != fields[6]:
                                fields[6] = updated_filter
                                modified = True
                        else:
                            target_gt = haploid_genotype(
                                fmt,
                                sample_fields,
                                alt_fraction=haploid_alt_fraction,
                                ref_fraction=haploid_ref_fraction,
                                min_informative_ad=haploid_min_informative_ad,
                            )
                            if target_gt is not None and sample_fields[gt_idx] != target_gt:
                                sample_fields[gt_idx] = target_gt
                                fields[9] = ":".join(sample_fields)
                                modified = True
            new_lines.append("\t".join(fields))
        if added_low_support and not has_low_support_header:
            chrom_idx = next(
                (i for i, item in enumerate(new_lines) if item.startswith("#CHROM\t")),
                0,
            )
            new_lines.insert(chrom_idx, _LOW_SUPPORT_HEADER)
            modified = True
        if modified:
            tmp_vcf = output_dir / "mod_haploid.vcf"
            tmp_vcf.write_text("\n".join(new_lines) + "\n")
            filtered.unlink(missing_ok=True)
            run_tool(["bcftools", "view", "-o", str(filtered), "-O", "z", str(tmp_vcf)])
            tmp_vcf.unlink(missing_ok=True)

    run_tool(["bcftools", "index", str(filtered)])

    # Remove intermediate normalized VCF
    norm_vcf.unlink(missing_ok=True)

    return filtered


def haploid_genotype(
    fmt: list[str],
    sample_fields: list[str],
    *,
    alt_fraction: float = 0.5,
    ref_fraction: float = 0.2,
    min_informative_ad: int = 3,
) -> str | None:
    """Return the haploid genotype implied by allele-specific read support.

    Reads were partitioned by allele length, so each site asks REF versus ALT among
    reads supporting either allele: ``ALT_i / sum(AD)``. Reads supporting neither
    (for example other homopolymer lengths) count in DP but not in AD, so FORMAT/AF
    (ALT/DP) undercounts and is used only when AD is absent, malformed or zero.
    Negative AD entries are rejected as uninformative, and AD support requires
    ``sum(AD) >= min_informative_ad`` before emitting a genotype call.
    Returns None for the ambiguous band [ref_fraction, alt_fraction) or no evidence.
    """
    if type(min_informative_ad) is not int or min_informative_ad < 1:
        raise ValueError("min_informative_ad must be an integer >= 1")
    ad_status, depths = _parse_ad(fmt, sample_fields)
    if ad_status == "negative":
        return None
    has_missing_af = False
    fractions: list[tuple[int, float]] = []
    if ad_status == "present":
        total_ad = sum(depths)
        if total_ad < min_informative_ad:
            return None
        fractions = [(idx, depth / total_ad) for idx, depth in enumerate(depths[1:], start=1)]
    else:
        fractions, has_missing_af = _parse_af(fmt, sample_fields)
    if not fractions:
        return None
    best_idx, best = max(fractions, key=lambda item: item[1])
    if best >= alt_fraction:
        return f"{best_idx}/{best_idx}"
    if has_missing_af:
        return None
    return "0/0" if best < ref_fraction else None


def select_vcf_sample(vcf_path: Path, sample: str | None = None) -> str:
    """Select one VCF sample, rejecting missing or ambiguous selections."""
    samples = run_tool(["bcftools", "query", "-l", str(vcf_path)]).splitlines()
    if sample is not None:
        if sample not in samples:
            raise ValueError(f"VCF sample {sample!r} is not present in {vcf_path}")
        return sample
    if len(samples) != 1:
        raise ValueError(f"Select an explicit sample: VCF has {len(samples)} samples")
    return samples[0]


def parse_vcf_genotypes(vcf_path: Path, sample: str | None = None) -> list[dict]:
    """Return selected-sample variant identity, quality, genotype and phase set.

    Missing QUAL and PS are represented by None. Tool failures and malformed
    records propagate; an empty list means a successful query with no records.
    """
    return parse_vcf_variants(vcf_path, sample=sample)


def parse_vcf_variants(vcf_path: Path, sample: str | None = None) -> list[dict]:
    """Parse CHROM/POS/REF/ALT/QUAL/GT/PS without silently dropping bad records."""
    selected_sample = select_vcf_sample(vcf_path, sample)
    output = run_tool(
        [
            "bcftools",
            "query",
            "-u",
            "-f",
            "%CHROM\\t%POS\\t%REF\\t%ALT\\t%QUAL[\\t%GT\\t%PS]\\n",
            "-s",
            selected_sample,
            str(vcf_path),
        ]
    )
    variants: list[dict] = []
    for line in output.splitlines():
        fields = line.split("\t")
        if len(fields) != 7:
            raise ValueError(f"Malformed VCF query record: {line!r}")
        chrom, position, ref, alt, quality, genotype, phase_set = fields
        pos = int(position)
        qual = None if quality == "." else float(quality)
        if not chrom or pos < 1 or not ref or not alt:
            raise ValueError(f"Invalid VCF variant identity: {line!r}")
        if qual is not None and (not math.isfinite(qual) or qual < 0):
            raise ValueError(f"Invalid VCF quality: {quality!r}")
        if re.fullmatch(r"(?:[0-9]+|\.)(?:[/|](?:[0-9]+|\.))*", genotype) is None:
            raise ValueError(f"Invalid VCF genotype: {genotype!r}")
        if "/" in genotype and "|" in genotype:
            raise ValueError(f"Mixed genotype separators: {genotype!r}")
        indices = re.split(r"[/|]", genotype)
        if any(int(index) > len(alt.split(",")) for index in indices if index != "."):
            raise ValueError(f"Genotype allele index exceeds ALT count: {genotype!r}")
        variants.append(
            {
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "qual": qual,
                "genotype": genotype,
                "phase_set": None if phase_set == "." else phase_set,
                "sample": selected_sample,
            }
        )
    return variants
