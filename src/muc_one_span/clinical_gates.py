"""Evidence gates applied before a clinical decision banner is chosen.

Pure functions over summary dictionaries: they never read files or run tools.
Missing evidence is never treated as support.
"""

from __future__ import annotations

from typing import Any

from muc_one_span.settings import DEFAULT_SETTINGS

SUPPORTED_VCF_STATUSES = frozenset({"exact_sequence_concordance"})
# Per-allele depth statuses that block a negative call and a PATHOGENIC carrier.
LOW_DEPTH_STATUSES = frozenset({"low", "insufficient"})
ADEQUATE_DEPTH = "adequate"
# "No per-allele depth measured" (the ladder marks both alleles so without a BAM). It
# defers to the legacy total-read gate only while no allele carries an assessed status.
DEPTH_NOT_ASSESSED = "not_assessed"
ASSESSED_DEPTH_STATUSES = frozenset({ADEQUATE_DEPTH, *LOW_DEPTH_STATUSES})
# A depth_basis that is not a string cannot name a read count: the gate fails closed.
INVALID_DEPTH_BASIS = "invalid_depth_basis"
UNRECOGNISED_BASIS = "unrecognised depth basis"
# read_support.status values a producer may emit; only "supported" is support.
READ_SUPPORT_STATUSES = frozenset(
    {"supported", "insufficient_depth", "discordant", "not_supported", "not_localized"}
)
_DEPTH_BASIS_LABELS = {
    "primary_alignment_records": "primary alignments",
    "spanning_reads": "spanning reads",
}


def mutation_supported(mutation: dict[str, Any]) -> bool:
    """Return True only for explicit sequence-level support (VCF or read evidence).

    ``read_support.status == "supported"`` is accepted for read-level evidence.
    A legacy ``vcf_support=True`` without a status keeps its historical meaning;
    a missing ``vcf_support`` key is not support.
    """
    read_support = mutation.get("read_support")
    if isinstance(read_support, dict) and read_support.get("status") == "supported":
        return True
    if mutation.get("vcf_support") is True:
        status = mutation.get("vcf_support_status")
        return status is None or status in SUPPORTED_VCF_STATUSES
    return False


LEGACY_MIN_TOTAL_READS = (
    DEFAULT_SETTINGS.clinical_decision.legacy_min_total_reads
)  # deprecated alias

_GENOTYPE_REASONS = {
    "heterozygous_within_length_partition": (
        "heterozygous call left within the length-partitioned allele; "
        "consensus uses unresolved (IUPAC) selection"
    ),
    "unresolved_genotype_records": "conflicting or incomplete genotype records",
    "residual_heterogeneity": (
        "residual read heterogeneity on this allele "
        "(possible unresolved mixture, chimera or mosaicism)"
    ),
}


def is_benign_in_frame(mutation: dict[str, Any]) -> bool:
    """Return True only for a confirmed, resolved, supported benign in-frame event.

    Confirmed exact-template benign in-frame dictionary events (e.g.
    ``insCCC_benign``) never trigger ``PATHOGENIC`` and do not force
    ``INCONCLUSIVE``. Unresolved, novel, unsupported, or ambiguous in-frame
    indels (such as HG002's 18-bp insertion without a dictionary template)
    return False and stay ``INCONCLUSIVE``.
    """
    return (
        mutation.get("mutation_type") == "benign_inframe"
        and mutation.get("template_match") is True
        and bool(mutation.get("mutation_name"))
        and mutation.get("frameshift") is False
        and mutation.get("produces_muc1_fs") is not True
        and mutation.get("reading_frame_shift", "in_frame") == "in_frame"
        and mutation.get("localization_status") != "ambiguous"
        and mutation_supported(mutation)
    )


def mutation_blockers(mutation: dict[str, Any]) -> list[str]:
    """List every reason an observed mutation cannot support a PATHOGENIC banner."""
    blockers: list[str] = []
    is_frameshift = mutation.get("frameshift") is True
    if not is_frameshift:
        blockers.append("frameshift not established")
    if mutation.get("mutation_type") == "benign_inframe":
        blockers.append("benign in-frame variant (does not produce MUC1-fs)")
    elif mutation.get("reading_frame_shift") == "+2_mod3":
        blockers.append("non-canonical frameshift (+2/-1 mod 3; does not produce MUC1-fs)")
    elif mutation.get("premature_stop_before_canonical_ptc") is True:
        blockers.append(
            "premature stop codon before canonical Exon-2 PTC (does not produce MUC1-fs)"
        )
    elif (
        is_frameshift
        and "produces_muc1_fs" in mutation
        and mutation.get("produces_muc1_fs") is not True
    ):
        blockers.append("does not produce canonical Exon-2 MUC1-fs protein")
    if mutation.get("template_match") is not True or not mutation.get("mutation_name"):
        blockers.append("event identity not established (no exact dictionary template)")
    if mutation.get("localization_status") == "ambiguous":
        blockers.append("localization ambiguous")
    if not mutation_supported(mutation):
        read_support = mutation.get("read_support")
        status = mutation.get("vcf_support_status")
        if isinstance(read_support, dict):
            state = read_support.get("status") or "status unavailable"
            blockers.append(f"read-level support {state}")
        elif status == "heterozygous_genotype_unresolved":
            blockers.append("heterozygous genotype not resolved to one allele")
        else:
            blockers.append(
                f"no explicit sequence-level support ({status or 'status unavailable'})"
            )
    return blockers


def depth_assessed(alleles: list[Any]) -> bool:
    """True when any allele carries an assessed per-allele depth status."""
    return any(
        isinstance(info, dict)
        and isinstance(info.get("depth_status"), str)
        and info["depth_status"] in ASSESSED_DEPTH_STATUSES
        for info in alleles
    )


def depth_gate_failure(info: Any, *, assessed: bool = True) -> str | None:
    """The allele's failing depth status, or None when its per-allele depth gate passes.

    Low statuses always fail. When ``depth_basis`` is present the gate fails closed on
    any status other than ``"adequate"`` (a typo, a missing value or an unknown
    producer value), except ``"not_assessed"`` while no allele is ``assessed`` (the
    legacy total-read fallback then applies). A non-string ``depth_basis`` fails as
    ``"invalid_depth_basis"``. Legacy summaries without a basis keep their historical
    behaviour.
    """
    if not isinstance(info, dict):
        return None
    status, basis = info.get("depth_status"), info.get("depth_basis")
    if basis is not None and not isinstance(basis, str):
        return INVALID_DEPTH_BASIS
    if isinstance(status, str) and status in LOW_DEPTH_STATUSES:
        return status
    if not basis or status == ADEQUATE_DEPTH:
        return None
    if status == DEPTH_NOT_ASSESSED and not assessed:
        return None
    return "missing" if status is None else str(status)


def allele_gate_reasons(info: Any, label: str, *, assessed: bool = True) -> list[str]:
    """Reasons an allele's selection, genotype, length or depth prevents a negative call.

    ``assessed`` says whether any allele of the sample has an assessed depth status
    (see :func:`depth_gate_failure`); the fail-closed default treats it as assessed.
    """
    if not isinstance(info, dict) or not info:
        return []
    reasons: list[str] = []
    selection = info.get("selection_status")
    if isinstance(selection, str) and selection.startswith("unresolved"):
        fraction = info.get("secondary_mode_fraction")
        detail = "" if fraction is None else f"; secondary mode fraction {fraction}"
        extra = f" {info['selection_detail']}" if info.get("selection_detail") else ""
        reasons.append(f"{label}: allele selection unresolved ({selection}{detail}).{extra}")
    length, reference_length = info.get("length"), info.get("reference_length")
    length_status = info.get("length_status")
    if length_status is None:  # Legacy summary without selection_qc: compare conservatively.
        differs = (
            isinstance(length, int) and isinstance(reference_length, int)
        ) and length != reference_length
    else:
        differs = length_status == "cluster_center_differs_from_consensus_contig"
    if differs:
        reasons.append(
            f"{label}: reported length {length} differs from the consensus contig length "
            f"{reference_length}."
        )
    failed = depth_gate_failure(info, assessed=assessed)
    basis = info.get("depth_basis") or "primary_alignment_records"
    basis_ok = isinstance(basis, str)
    basis_label = _DEPTH_BASIS_LABELS.get(basis, basis) if basis_ok else UNRECOGNISED_BASIS
    if failed in LOW_DEPTH_STATUSES:
        reasons.append(
            f"{label}: {info.get(basis)} {basis_label}, below the "
            f"per-allele depth gate ({info.get('depth_threshold')})."
        )
    elif failed is not None:
        reasons.append(
            f"{label}: per-allele depth status {failed!r} ({basis_label}) is not "
            f"'{ADEQUATE_DEPTH}'; the depth gate fails closed."
        )
    genotype = info.get("allele_genotype_status")
    if genotype in _GENOTYPE_REASONS:
        reasons.append(f"{label}: {_GENOTYPE_REASONS[genotype]}.")
    return reasons
