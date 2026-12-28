"""Sample- and allele-level selection detail and hybrid summary block assembly."""

from __future__ import annotations

import json
import statistics
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from muc_one_span.hybrid.allele_fields import UNCONFIRMED_SPLIT_STATUS, selection_detail
from muc_one_span.hybrid.assign import OFF_TARGET, UNDECIDED
from muc_one_span.hybrid.evidence import FRACTION_DECIMALS
from muc_one_span.hybrid.lengths import LengthModel
from muc_one_span.hybrid.spans import ReadCategories
from muc_one_span.settings import HybridSettings


def write_allele_consensus(output_dir: Path, name: str, cons: str, n_reads: int) -> Path:
    """Write one hybrid allele consensus FASTA and context JSON sidecar."""
    path = output_dir / f"consensus_{name}.fa"
    path.write_text(f">{name}\n{cons}\n")
    context = {"engine": "hybrid", "reads": n_reads, "full_consensus_path": str(path)}
    (output_dir / f"consensus_{name}_context.json").write_text(
        json.dumps({**context, "vcf_path": None}, indent=2) + "\n"
    )
    return path


def insufficient_peaks_message(
    model: LengthModel, n_spanning: int, settings: HybridSettings
) -> str:
    """Actionable InsufficientEvidenceError message when no length peak clears min_peak_reads."""
    base = (
        f"hybrid: no allele length peak passed the thresholds "
        f"(spanning_reads={n_spanning}, min_peak_reads={settings.min_peak_reads}"
    )
    if not model.rejected:
        return f"{base})"
    top_rej = ", ".join(
        f"{r['units']}u ({r['support']} reads, {r['reason']})" for r in model.rejected[:3]
    )
    return f"{base}; rejected: {top_rej})"


def allele_selection_detail(
    model: LengthModel,
    n_groups: int,
    unassigned: int,
    unassigned_fraction: float,
    *,
    own_unresolved: list[str],
    other_unresolved_alleles: list[str],
    suffix: str = "",
) -> str:
    """Per-allele selection detail attributing unresolved sites only to the owning allele."""
    detail = selection_detail(
        model, n_groups, unassigned, unassigned_fraction, unresolved_sites=own_unresolved
    )
    if not own_unresolved and other_unresolved_alleles:
        others = ", ".join(other_unresolved_alleles)
        detail += f" Unresolved site(s) on {others}."
    return detail + suffix


def per_allele_selection_details(
    model: LengthModel,
    n_groups: int,
    unassigned: int,
    unassigned_fraction: float,
    *,
    allele_peaks: Sequence[tuple[str, int]],
    located_by_peak: dict[int, dict[str, list[str]]],
    unresolved_records: Sequence[dict[str, Any]],
    unresolved_peak_idxs: Sequence[int],
    suffix: str = "",
) -> dict[str, str]:
    """Build per-allele ``selection_detail`` strings and tag ``unresolved_records`` with ``allele``."""
    peak_alleles: dict[int, list[str]] = {}
    for name, p_idx in allele_peaks:
        peak_alleles.setdefault(p_idx, []).append(name)
    multi_peak = len(peak_alleles) >= 2
    for rec, p_idx in zip(unresolved_records, unresolved_peak_idxs, strict=True):
        if multi_peak and len(owners := peak_alleles.get(p_idx, [])) == 1:
            rec.setdefault("allele", owners[0])
    kept_peaks = set(peak_alleles)
    dropped_unresolved = [
        s
        for p_idx in sorted(located_by_peak)
        if p_idx not in kept_peaks
        for b in UNCONFIRMED_SPLIT_STATUS
        for s in located_by_peak[p_idx].get(b, [])
    ]
    details: dict[str, str] = {}
    for name, p_idx in allele_peaks:
        p_loc = located_by_peak.get(p_idx, {})
        own = [s for b in UNCONFIRMED_SPLIT_STATUS for s in p_loc.get(b, [])]
        if dropped_unresolved:
            own = [*own, *dropped_unresolved]
        others = [
            o_name
            for o_name, o_idx in allele_peaks
            if o_idx != p_idx
            and any(located_by_peak.get(o_idx, {}).get(b) for b in UNCONFIRMED_SPLIT_STATUS)
        ]
        details[name] = allele_selection_detail(
            model,
            n_groups,
            unassigned,
            unassigned_fraction,
            own_unresolved=own,
            other_unresolved_alleles=others,
            suffix=suffix,
        )
    return details


def genomic_stoichiometry_skew(
    alleles: Mapping[str, Any], names: Sequence[str], assay: str, h: HybridSettings
) -> dict[str, Any] | None:
    """Return the genomic diploid stoichiometry skew warning block, or None."""
    if assay != "genomic" or len(names) != 2:
        return None
    n1 = alleles[names[0]]["spanning_reads"] + alleles[names[0]]["assigned_reads"]
    n2 = alleles[names[1]]["spanning_reads"] + alleles[names[1]]["assigned_reads"]
    if min(n1, n2) <= 0:
        return None
    skew = max(n1, n2) / min(n1, n2)
    if skew <= h.genomic_skew_ratio_threshold:
        return None
    return {
        "ratio": round(skew, 2),
        "threshold": h.genomic_skew_ratio_threshold,
        "allele_reads": [n1, n2],
        "warning": True,
    }


def build_hybrid_block(
    *,
    assay: str,
    poa_backend: str,
    unit_bp: int,
    cats: ReadCategories,
    model: LengthModel,
    n_unassigned: int,
    n_phase_leftover: int,
    unassigned_fraction: float,
    extra: Mapping[str, Sequence[str]],
    selection: str,
    detail: str,
    split_bases: list[str],
    unresolved_records: list[dict[str, Any]],
    quality_dropped: list[dict[str, Any]],
    quality_excluded: list[dict[str, Any]],
    dropped_groups: Sequence[Any],
    alleles: Mapping[str, Any],
    names: Sequence[str],
    h: HybridSettings,
) -> dict[str, Any]:
    """Assemble the ``summary['hybrid']`` / ``hybrid_reads.json`` provenance block."""
    block: dict[str, Any] = {
        "engine": "hybrid",
        "assay": assay,
        "poa_backend": poa_backend,
        "unit_bp": unit_bp,
        "read_categories": cats.counts(),
        "reservoir_downsampled": cats.reservoir_downsampled,
        "rejected_peaks": model.rejected,
        "short_product_fraction": round(model.short_product_fraction, FRACTION_DECIMALS),
        "dimer_product_reads": len(model.dimer_products),
        "dimer_product_fraction": round(model.dimer_product_fraction, FRACTION_DECIMALS),
        "slippage_product_reads": len(model.slippage_products),
        "slippage_product_fraction": round(model.slippage_product_fraction, FRACTION_DECIMALS),
        "unassigned_spanning_reads": n_unassigned,
        "phase_unassigned_spanning_reads": n_phase_leftover,
        "unassigned_spanning_fraction": round(unassigned_fraction, FRACTION_DECIMALS),
        "undecided_reads": len(extra[UNDECIDED]),
        "off_target_reads": len(extra[OFF_TARGET]),
        "selection_status": selection,
        "selection_detail": detail,
        "split_bases": split_bases,
        "unresolved_sites": unresolved_records,
        "quality_associated_sites": quality_dropped,
        "quality_excluded_groups": quality_excluded,
        "dropped_groups": [
            {
                "spanning_reads": len(g.members),
                "median_units": round(statistics.median(m.length for m in g.members) / unit_bp),
                "split_basis": g.basis,
            }
            for g in dropped_groups
        ],
    }
    if (skew_block := genomic_stoichiometry_skew(alleles, names, assay, h)) is not None:
        block["genomic_stoichiometry_skew"] = skew_block
    return block
