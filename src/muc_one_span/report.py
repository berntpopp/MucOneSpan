"""Self-contained HTML report generation.

Requires the ``jinja2`` package, which is an optional dependency.
Install with: ``pip install muc_one_span[report]``
"""

from __future__ import annotations

import math
from datetime import datetime, timezone
from pathlib import Path

try:
    from jinja2 import Environment, PackageLoader

    _HAS_JINJA2 = True
except ImportError:
    _HAS_JINJA2 = False

from typing import Any

from muc_one_span.clinical_gates import (
    LOW_DEPTH_STATUSES,
    allele_gate_reasons,
    compound_frameshift_reasons,
    depth_assessed,
    depth_gate_failure,
    genomic_stoichiometry_warnings,
    inherit_allele_muc1_fs,
    is_benign_in_frame,
    mutation_blockers,
)
from muc_one_span.config import RepeatDictionary, load_repeat_dictionary
from muc_one_span.decision_settings import resolve_decision_settings
from muc_one_span.muc1_fs import summarize_summary_muc1_fs
from muc_one_span.nomenclature import enrich_mutation_record
from muc_one_span.report_assets import (
    REPORT_IGV_MODES,
    REPORT_IGV_OFF,
    igv_payload,
    igv_provenance,
)
from muc_one_span.settings import ClinicalDecisionSettings
from muc_one_span.stage_concordance import stage_concordance_caveats, stage_concordance_reasons
from muc_one_span.subclonal_qc import extract_subclonal_qc, subclonal_qc_reasons
from muc_one_span.version import __version__


def _enrich_mutation_nomenclature(
    mutation: dict, repeat_dict: RepeatDictionary | None = None
) -> dict:
    """Enrich a detected mutation dict with HGVS cDNA and repeat form."""
    return enrich_mutation_record(mutation, repeat_dict=repeat_dict)


_DEFAULT_ENRICH_MUTATION = _enrich_mutation_nomenclature


# Readable labels for status enums the HTML report shows; any other value is rendered
# by `status_label`'s generic fallback (underscores to spaces, first letter capitalised).
STATUS_LABELS = {
    "not_applicable_dictionary_fit_heuristic": "Not applicable (dictionary-fit heuristic)",
}
# Colour bands of the Quality Metrics progress bars, in percent: at or above GOOD is
# green, at or above OK yellow, else red. Presentation only; no decision uses them.
QUALITY_BAND_GOOD_PCT = 80
QUALITY_BAND_OK_PCT = 50


def status_label(value: str) -> str:
    """Human-readable label for a status enum value shown in the HTML report."""
    if value in STATUS_LABELS:
        return STATUS_LABELS[value]
    text = value.replace("_", " ")
    return text[:1].upper() + text[1:]


def _exact_match_percentage(value: Any) -> float | None:
    """Validate the producer's 0-100 percent contract without guessing units."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    return float(value) if 0 <= value <= 100 and math.isfinite(value) else None


def _execution_context(summary: dict, execution_status: dict | None) -> dict[str, Any]:
    """Prefer explicitly supplied provenance; never guess a sidecar location."""
    record = execution_status if execution_status is not None else summary.get("run_status")
    if record is None:
        return {"label": "Execution status unavailable (legacy input)", "warning": None}
    status = record.get("status") if isinstance(record, dict) else None
    if not isinstance(status, str):
        status = None
    labels = {
        "completed": "Completed",
        "analysis_completed": "Analysis completed; report generated",
        "execution_failed": "Execution failed",
        "interrupted": "Interrupted",
        "insufficient_evidence": "Insufficient evidence",
        "running": "Running",
    }
    label = (
        labels.get(status, "Unknown execution status")
        if status is not None
        else "Unknown execution status"
    )
    warning = None
    if status not in {"completed", "analysis_completed"}:
        warning = (
            f"{label}. Execution does not establish a completed analysis. "
            "Existing mutation evidence is retained; absence of detected mutations "
            "cannot establish a negative result."
        )
    return {"label": label, "warning": warning}


def compute_clinical_decision(
    summary: dict[str, Any],
    *,
    execution_status: dict | None = None,
    settings: ClinicalDecisionSettings | None = None,
) -> dict[str, Any]:
    """Derive the 3-state clinical decision banner after all evidence gates.

    Gate order: each observed mutation must pass frameshift, event identity,
    localization, explicit support and carrier-allele depth before it can make
    the banner PATHOGENIC. NEGATIVE additionally requires completed execution,
    resolved allele selection, genotype and length, adequate depth and no
    uncertain observed event. Legacy summaries without per-allele depth fall
    back to the total-read threshold.

    ``settings`` overrides thresholds recorded on *summary* (see
    ``decision_settings.resolve_decision_settings``); the resolved values and
    their source are returned under ``"thresholds"``.
    """
    execution = _execution_context(summary, execution_status)
    decision_settings, threshold_source = resolve_decision_settings(summary, settings)
    classifications = summary.get("classifications", {})
    alleles = summary.get("alleles", {})
    a1 = alleles.get("allele_1", {}) if isinstance(alleles, dict) else {}
    a2 = alleles.get("allele_2", {}) if isinstance(alleles, dict) else {}
    carriers = {"allele_1": a1, "allele_2": a2}
    assessed = depth_assessed([a1, a2])
    total_reads = (a1.get("reads", 0) or 0) + (a2.get("reads", 0) or 0)
    low_coverage = (
        not assessed
        and total_reads < decision_settings.legacy_min_total_reads
        and (bool(a1) or bool(a2))
    )

    pathogenic_mutations: list[dict[str, Any]] = []
    uncertain_mutations: list[dict[str, Any]] = []
    benign_mutations: list[dict[str, Any]] = []
    for allele_key, acls in classifications.items():
        if not isinstance(acls, dict):
            continue
        carrier = carriers.get(allele_key) or {}
        allele_muc1_fs = acls.get("muc1_fs") if isinstance(acls.get("muc1_fs"), dict) else None
        for mut in acls.get("mutations", []):
            if not isinstance(mut, dict):
                continue
            mut_copy = dict(mut)
            mut_copy["allele"] = allele_key
            inherit_allele_muc1_fs(mut_copy, allele_muc1_fs)
            depth_blockers: list[str] = []
            carrier_depth = depth_gate_failure(carrier, assessed=assessed)
            if carrier_depth in LOW_DEPTH_STATUSES:
                depth_blockers.append("carrying allele is below the per-allele depth gate")
            elif carrier_depth is not None:
                depth_blockers.append(
                    f"carrying allele depth status {carrier_depth!r} is not adequate"
                )
            if low_coverage:
                depth_blockers.append("total read depth is below the diagnostic threshold")
            blockers = mutation_blockers(mut_copy) + depth_blockers
            mut_copy["decision_blockers"] = blockers
            if is_benign_in_frame(mut_copy) and not depth_blockers:
                benign_mutations.append(mut_copy)
            else:
                (uncertain_mutations if blockers else pathogenic_mutations).append(mut_copy)

    ambiguous_bases = sum(
        acls.get("ambiguous_bases", 0)
        for acls in classifications.values()
        if isinstance(acls, dict)
    )

    reconstruction_reasons: list[str] = []
    if not bool(alleles.get("homozygous")):
        for a_key, a_info in (("Allele 1", a1), ("Allele 2", a2)):
            if not a_info:
                continue
            if a_info.get("independent_haplotype_evidence") is False:
                reconstruction_reasons.append(
                    f"{a_key}: Reconstruction incomplete; independent biological haplotype evidence not established."
                )
            elif a_info.get("phase_status") in (
                "unphased",
                "missing_phase_set",
                "disconnected_phase_sets",
                "conflicting_variant_records",
            ):
                reconstruction_reasons.append(
                    f"{a_key}: Genotype phase is unphased or conflicting."
                )
            elif a_info.get("reconstruction_status") in (
                "not_separately_resolved",
                "candidate_reference_confidence_unverified",
            ) and a_info.get("candidate_duplicate_of"):
                reconstruction_reasons.append(
                    f"{a_key}: Candidate reconstruction not separately resolved."
                )

    selection_reasons = (
        allele_gate_reasons(a1, "Allele 1", assessed=assessed)
        + allele_gate_reasons(a2, "Allele 2", assessed=assessed)
        + stage_concordance_reasons(a1, "Allele 1")
        + stage_concordance_reasons(a2, "Allele 2")
    )
    stage_caveats = [
        f"Quality caveat: {caveat}"
        for caveat in stage_concordance_caveats(a1, "Allele 1")
        + stage_concordance_caveats(a2, "Allele 2")
    ]
    benign_notes = [
        (
            f"{str(m.get('allele', 'allele')).replace('_', ' ').title()}: "
            f"Confirmed benign in-frame variant ({m.get('name') or m.get('mutation_name')} "
            f"at repeat unit {m.get('repeat_index', 'N/A')}) — does not produce MUC1-fs."
        )
        for m in benign_mutations
    ]
    muc1_fs_summary = summary.get("muc1_fs_summary")
    if not isinstance(muc1_fs_summary, dict):
        muc1_fs_summary = summarize_summary_muc1_fs(summary)
    compound_reasons = compound_frameshift_reasons(summary, muc1_fs_summary)
    skew_warnings = genomic_stoichiometry_warnings(summary)
    subclonal_qc = extract_subclonal_qc(summary)
    subclonal_reasons = subclonal_qc_reasons(subclonal_qc)

    if pathogenic_mutations and not compound_reasons and not subclonal_reasons:
        state = "PATHOGENIC"
        title = "Pathogenic Variant Detected (ADTKD-MUC1)"
        badge_label = "PATHOGENIC"
        badge_class = "badge-danger"
        banner_class = "decision-pathogenic"
        details: list[str] = []
        for m in pathogenic_mutations:
            m_name = m.get("name") or m.get("mutation_name", "Unknown variant")
            rep_idx = m.get("repeat_index", "N/A")
            h_form = m.get("hgvs_repeat_form") or m.get("repeat_relative_coordinate", "")
            c_form = m.get("hgvs_cdna", "")
            supp = m.get("support_status", "")
            allele_name = str(m.get("allele", "allele")).replace("_", " ").title()
            det = f"{allele_name}: {m_name} at repeat unit {rep_idx}"
            if h_form:
                det += f" ({h_form})"
            if c_form and c_form != "transcript_coordinate_unresolved":
                det += f" [{c_form}]"
            if supp:
                det += f" - Evidence: {supp}"
            details.append(det)
        for m in uncertain_mutations:
            m_name = m.get("name") or m.get("mutation_name", "Unknown variant")
            rep_idx = m.get("repeat_index", "N/A")
            allele_name = str(m.get("allele", "allele")).replace("_", " ").title()
            details.append(
                f"{allele_name}: Additional uncertain variant ({m_name} at repeat {rep_idx}) observed."
            )
        details.extend(benign_notes)
        details.extend(
            f"Quality caveat: {reason}" for reason in selection_reasons + reconstruction_reasons
        )
        details.extend(stage_caveats)
        details.extend(skew_warnings)
        summary_text = (
            "A pathogenic frameshift variant was identified in the MUC1 VNTR region. "
            "This finding is consistent with autosomal dominant tubulointerstitial "
            "kidney disease (ADTKD-MUC1)."
        )
        recommendations = (
            "Recommend genetic counseling and nephrology clinical correlation. "
            "Cascade variant testing is available for at-risk family members."
        )
    elif (
        low_coverage
        or ambiguous_bases > decision_settings.max_ambiguous_bases
        or execution["warning"] is not None
        or bool(uncertain_mutations)
        or bool(reconstruction_reasons)
        or bool(selection_reasons)
        or bool(compound_reasons)
        or bool(subclonal_reasons)
    ):
        state = "INCONCLUSIVE"
        title = "Inconclusive / Quality Warning"
        badge_label = "INCONCLUSIVE"
        badge_class = "badge-warning"
        banner_class = "decision-inconclusive"
        reasons: list[str] = []
        if execution["warning"]:
            reasons.append(execution["warning"])
        if low_coverage:
            reasons.append(
                f"Total read depth ({total_reads} reads) is below diagnostic threshold "
                f"({decision_settings.legacy_min_total_reads} reads)."
            )
        if ambiguous_bases > decision_settings.max_ambiguous_bases:
            reasons.append(
                f"High number of ambiguous consensus bases ({ambiguous_bases}) detected."
            )
        for m in pathogenic_mutations:
            m_name = m.get("name") or m.get("mutation_name", "Unknown variant")
            rep_idx = m.get("repeat_index", "N/A")
            allele_name = str(m.get("allele", "allele")).replace("_", " ").title()
            reasons.append(
                f"{allele_name}: Observed variant ({m_name} at repeat {rep_idx}) "
                "withheld from PATHOGENIC by fail-closed clinical review gate."
            )
        for m in uncertain_mutations:
            m_name = m.get("name") or m.get("mutation_name", "Unknown variant")
            rep_idx = m.get("repeat_index", "N/A")
            allele_name = str(m.get("allele", "allele")).replace("_", " ").title()
            blocker_text = "; ".join(m.get("decision_blockers", []))
            reasons.append(
                f"{allele_name}: Observed sequence variant ({m_name} at repeat {rep_idx}) "
                f"is inconclusive ({blocker_text or 'in-frame or ambiguous localization/support'})."
            )
        reasons.extend(compound_reasons)
        reasons.extend(subclonal_reasons)
        if reconstruction_reasons:
            reasons.extend(reconstruction_reasons)
        reasons.extend(selection_reasons)
        if not reasons:
            reasons.append("Quality control metrics did not meet validation standards.")
        reasons.extend(benign_notes)
        reasons.extend(stage_caveats)
        reasons.extend(skew_warnings)
        summary_text = (
            "The test result is inconclusive due to execution, quality or coverage limitations. "
            "No definitive clinical call can be rendered."
        )
        details = reasons
        recommendations = (
            "Orthogonal diagnostic validation or repeat sequencing with higher target "
            "depth is recommended prior to clinical decision-making."
        )
    else:
        state = "NO_PATHOGENIC_VARIANT_DETECTED"
        title = "No Pathogenic Variant Detected"
        badge_label = "NEGATIVE"
        badge_class = "badge-success"
        banner_class = "decision-negative"
        summary_text = (
            "No known ADTKD-MUC1 pathogenic variants (dupC, dupA, or related frameshifts) "
            "were detected across the reconstructed MUC1 VNTR alleles."
        )
        details = [
            f"Allele 1: {a1.get('length', 'N/A')} repeats ({a1.get('canonical_repeats', 'N/A')} canonical units) - {a1.get('reads', 0)} reads",
            f"Allele 2: {a2.get('length', 'N/A')} repeats ({a2.get('canonical_repeats', 'N/A')} canonical units) - {a2.get('reads', 0)} reads",
            *benign_notes,
            *stage_caveats,
            *skew_warnings,
        ]
        recommendations = (
            "A negative result significantly reduces the likelihood of ADTKD-MUC1 caused by "
            "VNTR frameshift mutations. It does not exclude variants outside the VNTR or other "
            "genetic causes of kidney disease."
        )

    multiplicity_caveat = None
    l1 = a1.get("length")
    l2 = a2.get("length")
    is_single_length = (
        (l1 is not None and l2 is not None and l1 == l2)
        or bool(alleles.get("homozygous"))
        or (bool(a1) and not bool(a2))
    )
    if is_single_length and state != "PATHOGENIC":
        multiplicity_caveat = (
            "Single allele length observed; second allele not established. "
            "Preferential PCR amplification or allelic drop-out cannot be excluded; "
            "apparent homozygosity should be interpreted with clinical caution."
        )
    elif is_single_length and state == "PATHOGENIC":
        multiplicity_caveat = (
            "Single allele length observed with pathogenic mutation; second allele not established. "
            "A second unamplified or co-migrating wild-type or mutated allele cannot be excluded."
        )

    rs4072037 = {
        k: dict(v["rs4072037"])
        for k, v in (("allele_1", a1), ("allele_2", a2))
        if isinstance(v.get("rs4072037"), dict)
    }
    return {
        "execution": execution,
        "state": state,
        "title": title,
        "badge_label": badge_label,
        "badge_class": badge_class,
        "banner_class": banner_class,
        "summary": summary_text,
        "details": details,
        "recommendations": recommendations,
        "multiplicity_caveat": multiplicity_caveat,
        "benign_mutations": benign_mutations,
        "muc1_fs_summary": muc1_fs_summary,
        "subclonal_qc": subclonal_qc,
        "warnings": skew_warnings,
        **({"rs4072037": rs4072037} if rs4072037 else {}),
        "thresholds": {
            "max_ambiguous_bases": decision_settings.max_ambiguous_bases,
            "legacy_min_total_reads": decision_settings.legacy_min_total_reads,
            "source": threshold_source,
        },
    }


def generate_report(
    summary: dict,
    output_path: Path,
    sample_name: str = "unknown",
    tool_versions: dict[str, str] | None = None,
    detailed_repeats: dict | None = None,
    *,
    report_igv: str = REPORT_IGV_OFF,
    bam_path: Path | None = None,
    vcf_path: Path | None = None,
    fasta_path: Path | None = None,
    bed_path: Path | None = None,
    vcf_paths: dict[str, Path] | None = None,
    execution_status: dict | None = None,
    annotation_tracks: list[tuple[str, Path]] | None = None,
    igv_flanking: int = 0,
    igv_window: int | None = None,
    igv_preferred_rows: list[str] | None = None,
    repeat_dict: RepeatDictionary | None = None,
) -> Path:
    """Render pipeline results as a self-contained HTML report.

    Args:
        summary: Pipeline result dictionary containing ``alleles``,
            ``classifications``, ``tool_versions``, and optionally
            ``pipeline_version``.
        output_path: Destination path for the HTML file.  Parent
            directories are created automatically.
        sample_name: Human-readable sample identifier shown in the
            report header.
        tool_versions: Optional mapping of tool name to version string.
            Falls back to ``summary["tool_versions"]`` when not given.
        detailed_repeats: Optional per-allele repeat classification
            details (``repeats``, ``mutations_detected``, ``confidence``).
            When provided, a collapsible "Detailed Repeat Table" section
            is included.
        report_igv: One of ``"embedded"``, ``"sidecar"``, or ``"off"``.
        bam_path: Optional BAM track for alignment visualization.
        vcf_path: Optional VCF track for variant visualization.
        fasta_path: Optional reference FASTA for alignment visualization.
        bed_path: Optional BED region for alignment visualization.
        vcf_paths: Allele-keyed VCF tracks, sorted by key and deduplicated by path.
            When supplied (including empty), takes precedence over vcf_path.
        execution_status: Authoritative execution provenance, overriding summary
            run_status. Missing legacy status retains prior evidence decisions.
            analysis_completed is reserved for the successful pipeline analysis
            before its report callback has returned; it is not terminal status.
        annotation_tracks: Optional (name, BED) IGV annotation tracks, in order.
        igv_flanking: Bases of reads/reference embedded around every locus row.
        igv_window: Optional initial view width around every locus row.
        igv_preferred_rows: Locus names to open first (the first one in the table).
        repeat_dict: Optional repeat dictionary forwarded to nomenclature enrichment
            so custom dictionaries are respected without reloading bundled JSON.

    Returns:
        The resolved *output_path* after writing the report.

    Raises:
        ImportError: If Jinja2 is not installed.
    """
    if not _HAS_JINJA2:
        raise ImportError(
            "Jinja2 is required for report generation. "
            "Install with: pip install muc_one_span[report]"
        )

    if report_igv not in REPORT_IGV_MODES:
        raise ValueError(
            f"Invalid report_igv mode {report_igv!r}; expected one of {REPORT_IGV_MODES}"
        )

    env = Environment(
        loader=PackageLoader("muc_one_span", "templates"),
        autoescape=True,
    )
    env.filters["exact_match_percentage"] = _exact_match_percentage
    env.filters["status_label"] = status_label
    template = env.get_template("report.html.j2")

    versions = tool_versions or summary.get("tool_versions", {})

    # Enrich classifications with HGVS nomenclature (load dictionary at most once).
    classifications = summary.get("classifications", {})
    use_default_enrich = _enrich_mutation_nomenclature is _DEFAULT_ENRICH_MUTATION
    has_mutations = any(
        isinstance(acls, dict) and bool(acls.get("mutations")) for acls in classifications.values()
    )
    effective_rd = (
        repeat_dict
        if repeat_dict is not None
        else (load_repeat_dictionary() if (use_default_enrich and has_mutations) else None)
    )
    enriched_classifications = {}
    for akey, acls in classifications.items():
        if isinstance(acls, dict):
            cls_copy = dict(acls)
            if "mutations" in cls_copy:
                cls_copy["mutations"] = [
                    (
                        _enrich_mutation_nomenclature(m, repeat_dict=effective_rd)
                        if use_default_enrich
                        else _enrich_mutation_nomenclature(m)
                    )
                    for m in cls_copy["mutations"]
                ]
            enriched_classifications[akey] = cls_copy
        else:
            enriched_classifications[akey] = acls

    summary_copy = dict(summary)
    summary_copy["classifications"] = enriched_classifications

    # Build IGV context if requested and reference FASTA is available
    igv_context = None
    igv_payload_b64 = None
    igv_provenance_str = None
    if report_igv != REPORT_IGV_OFF and fasta_path is not None:
        from muc_one_span.report_igv import build_igv_context

        contig_names = [
            allele["contig_name"]
            for _, allele in sorted(summary.get("alleles", {}).items())
            if isinstance(allele, dict) and allele.get("contig_name")
        ]
        igv_context = build_igv_context(
            output_dir=output_path.parent,
            fasta_path=fasta_path,
            bam_path=bam_path,
            vcf_path=vcf_path,
            vcf_paths=vcf_paths,
            bed_path=bed_path,
            annotation_tracks=annotation_tracks,
            report_igv=report_igv,
            flanking=igv_flanking,
            window=igv_window,
            contig_names=contig_names or None,
        )
        igv_context["preferred_rows"] = list(igv_preferred_rows or [])
        igv_payload_b64 = igv_payload(report_igv)
        igv_provenance_str = igv_provenance(report_igv)

    decision = compute_clinical_decision(summary_copy, execution_status=execution_status)

    html = template.render(
        sample_name=sample_name,
        summary=summary_copy,
        clinical_decision=decision,
        multiplicity_caveat=decision.get("multiplicity_caveat"),
        muc1_fs_summary=decision.get("muc1_fs_summary"),
        subclonal_qc=decision.get("subclonal_qc"),
        rs4072037=decision.get("rs4072037"),
        detailed_repeats=detailed_repeats,
        tool_versions=versions,
        pipeline_version=summary.get("pipeline_version", __version__),
        generated_at=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC"),
        igv=igv_context,
        igv_payload=igv_payload_b64,
        igv_provenance=igv_provenance_str,
        band_good=QUALITY_BAND_GOOD_PCT,
        band_ok=QUALITY_BAND_OK_PCT,
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(html, encoding="utf-8")
    return output_path
