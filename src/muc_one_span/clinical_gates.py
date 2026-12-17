"""Evidence gates applied before a clinical decision banner is chosen.

Pure functions over summary dictionaries: they never read files or run tools.
Missing evidence is never treated as support.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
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
    if mutation.get("compound_muc1_fs") is True:
        blockers.append(
            "compound cis MUC1-fs frameshift (multiple non-+1 mod 3 indels in cis; "
            "clinical review required)"
        )
    elif mutation.get("compound_frameshift_review") is True:
        blockers.append(
            "multiple frameshift indels detected in cis (compound frameshift review required)"
        )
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


def inherit_allele_muc1_fs(
    mut_copy: dict[str, Any], allele_muc1_fs: Mapping[str, Any] | None
) -> None:
    """Inherit allele-level Exon-2 MUC1-fs flags onto frameshift mutation records."""
    if allele_muc1_fs is None or mut_copy.get("frameshift") is not True:
        return
    if (
        "premature_stop_before_canonical_ptc" not in mut_copy
        and allele_muc1_fs.get("premature_stop_before_canonical_ptc") is True
    ):
        mut_copy["premature_stop_before_canonical_ptc"] = True
    if "reading_frame_shift" not in mut_copy and isinstance(
        allele_muc1_fs.get("reading_frame_shift"), str
    ):
        mut_copy["reading_frame_shift"] = allele_muc1_fs["reading_frame_shift"]
    if "produces_muc1_fs" not in mut_copy and isinstance(
        allele_muc1_fs.get("produces_muc1_fs"), bool
    ):
        mut_copy["produces_muc1_fs"] = allele_muc1_fs["produces_muc1_fs"]
    if "compound_muc1_fs" not in mut_copy and isinstance(
        allele_muc1_fs.get("compound_muc1_fs"), bool
    ):
        mut_copy["compound_muc1_fs"] = allele_muc1_fs["compound_muc1_fs"]
    if "compound_frameshift_review" not in mut_copy and isinstance(
        allele_muc1_fs.get("compound_frameshift_review"), bool
    ):
        mut_copy["compound_frameshift_review"] = allele_muc1_fs["compound_frameshift_review"]


def _compound_flags(obj: Any) -> tuple[bool, bool]:
    if not isinstance(obj, Mapping):
        return False, False
    comp_fs = obj.get("compound_muc1_fs") is True
    comp_rev = obj.get("compound_frameshift_review") is True or comp_fs
    return comp_fs, comp_rev


def _is_unsupported_artefact_allele(acls: Mapping[str, Any]) -> bool:
    """True when an allele has detected mutations and all are read-level not_supported."""
    muts = acls.get("mutations") or acls.get("mutations_detected")
    if not isinstance(muts, Sequence) or isinstance(muts, (str, bytes)):
        return False
    mut_dicts = [m for m in muts if isinstance(m, Mapping)]
    if not mut_dicts:
        return False
    return all(
        isinstance(rs := m.get("read_support"), Mapping)
        and rs.get("status") == "not_supported"
        and m.get("vcf_support") is not True
        for m in mut_dicts
    )


def compound_frameshift_reasons(
    summary: Mapping[str, Any],
    muc1_fs_summary: Mapping[str, Any] | None = None,
) -> list[str]:
    """Return fail-closed reasons when any allele or summary flags compound cis frameshift."""
    flagged: dict[str, bool] = {}
    ignored_alleles: set[str] = set()
    suppressed_alleles: set[str] = set()

    classifications = summary.get("classifications")
    if isinstance(classifications, Mapping):
        for akey in sorted(classifications):
            acls = classifications[akey]
            if isinstance(acls, Mapping) and _is_unsupported_artefact_allele(acls):
                ignored_alleles.add(str(akey))

    def _record(allele_key: str, comp_fs: bool, comp_rev: bool) -> None:
        if not comp_rev:
            return
        if allele_key in ignored_alleles:
            suppressed_alleles.add(allele_key)
            return
        flagged[allele_key] = flagged.get(allele_key, False) or comp_fs

    if isinstance(classifications, Mapping):
        for akey in sorted(classifications):
            acls = classifications[akey]
            if not isinstance(acls, Mapping):
                continue
            _record(str(akey), *_compound_flags(acls))
            _record(str(akey), *_compound_flags(acls.get("muc1_fs")))
            muts = acls.get("mutations") or acls.get("mutations_detected")
            if isinstance(muts, Sequence) and not isinstance(muts, (str, bytes)):
                for mut in muts:
                    _record(str(akey), *_compound_flags(mut))

    alleles = summary.get("alleles")
    if isinstance(alleles, Mapping):
        for akey in sorted(alleles):
            a_info = alleles[akey]
            if not isinstance(a_info, Mapping):
                continue
            _record(str(akey), *_compound_flags(a_info))
            _record(str(akey), *_compound_flags(a_info.get("muc1_fs")))

    if isinstance(muc1_fs_summary, Mapping):
        mfs_alleles = muc1_fs_summary.get("alleles")
        if isinstance(mfs_alleles, Mapping):
            for akey in sorted(mfs_alleles):
                _record(str(akey), *_compound_flags(mfs_alleles[akey]))
        sum_fs, sum_rev = _compound_flags(muc1_fs_summary)
        if sum_rev and not flagged:
            primary = muc1_fs_summary.get("primary_allele")
            key = str(primary) if isinstance(primary, str) and primary else "Sample"
            only_from_suppressed = key in ignored_alleles or (
                bool(suppressed_alleles)
                and (
                    (isinstance(mfs_alleles, Mapping) and bool(mfs_alleles))
                    or isinstance(classifications, Mapping)
                )
            )
            if not only_from_suppressed:
                _record(key, sum_fs, sum_rev)

    reasons: list[str] = []
    for key, comp_fs in flagged.items():
        label = key.replace("_", " ").title() if key != "Sample" else "Sample"
        if comp_fs:
            reasons.append(
                f"{label}: Compound cis MUC1-fs frameshift (+1 mod 3 from multiple "
                "non-+1 mod 3 indels in cis; clinical review required)."
            )
        else:
            reasons.append(
                f"{label}: Multiple frameshift indels detected in cis "
                "(compound frameshift review required)."
            )
    return reasons


def genomic_stoichiometry_warnings(summary: Mapping[str, Any]) -> list[str]:
    """Return warning caveats when ``hybrid.genomic_stoichiometry_skew.warning`` is True."""
    hybrid = summary.get("hybrid")
    if not isinstance(hybrid, Mapping):
        return []
    skew = hybrid.get("genomic_stoichiometry_skew")
    if not isinstance(skew, Mapping) or skew.get("warning") is not True:
        return []
    ratio = skew.get("ratio")
    threshold = skew.get("threshold")
    allele_reads = skew.get("allele_reads")
    parts: list[str] = []
    if isinstance(ratio, (int, float)) and not isinstance(ratio, bool) and math.isfinite(ratio):
        if (
            isinstance(threshold, (int, float))
            and not isinstance(threshold, bool)
            and math.isfinite(threshold)
        ):
            parts.append(f"ratio {ratio:.2f}:1 exceeds threshold {threshold:.2f}:1")
        else:
            parts.append(f"ratio {ratio:.2f}:1")
    if (
        isinstance(allele_reads, Sequence)
        and not isinstance(allele_reads, (str, bytes))
        and len(allele_reads) >= 2
    ):
        parts.append(f"allele reads {allele_reads[0]} vs {allele_reads[1]}")
    detail = f" ({'; '.join(parts)})" if parts else ""
    return [
        f"Quality caveat: Genomic diploid stoichiometry skew warning{detail}; "
        "interpret for possible allelic imbalance, mosaicism, or sample mixture."
    ]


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


def _legacy_min_total_reads(summary: Mapping[str, Any]) -> int:
    config = summary.get("configuration")
    settings = config.get("settings") if isinstance(config, Mapping) else None
    cd = settings.get("clinical_decision") if isinstance(settings, Mapping) else None
    if isinstance(cd, Mapping):
        val = cd.get("legacy_min_total_reads")
        if isinstance(val, int) and not isinstance(val, bool) and val >= 0:
            return val
    return DEFAULT_SETTINGS.clinical_decision.legacy_min_total_reads


def has_confirmed_pathogenic_mutation(summary: Mapping[str, Any]) -> bool:
    """Return True when at least one mutation passes all pathogenic and carrier-depth gates."""
    classifications = summary.get("classifications")
    if not isinstance(classifications, Mapping):
        return False
    alleles = summary.get("alleles")
    a1_raw = alleles.get("allele_1") if isinstance(alleles, Mapping) else None
    a2_raw = alleles.get("allele_2") if isinstance(alleles, Mapping) else None
    a1 = dict(a1_raw) if isinstance(a1_raw, Mapping) else {}
    a2 = dict(a2_raw) if isinstance(a2_raw, Mapping) else {}
    carriers = {"allele_1": a1, "allele_2": a2}
    assessed = depth_assessed([a1, a2])
    total_reads = (a1.get("reads", 0) or 0) + (a2.get("reads", 0) or 0)
    low_coverage = (
        not assessed and total_reads < _legacy_min_total_reads(summary) and (bool(a1) or bool(a2))
    )
    if low_coverage:
        return False
    for allele_key, acls in classifications.items():
        if not isinstance(acls, Mapping):
            continue
        if depth_gate_failure(carriers.get(allele_key) or {}, assessed=assessed) is not None:
            continue
        allele_mfs = acls.get("muc1_fs") if isinstance(acls.get("muc1_fs"), Mapping) else None
        muts = acls.get("mutations") or acls.get("mutations_detected")
        if not isinstance(muts, Sequence) or isinstance(muts, (str, bytes)):
            continue
        for mut in muts:
            if not isinstance(mut, Mapping):
                continue
            mut_copy = dict(mut)
            mut_copy["allele"] = allele_key
            inherit_allele_muc1_fs(mut_copy, allele_mfs)
            if not is_benign_in_frame(mut_copy) and not mutation_blockers(mut_copy):
                return True
    return False
