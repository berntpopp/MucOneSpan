"""Sample-level and diploid Exon-2 MUC1-fs summary aggregation and cis-indel reconciliation.

Note:
    MUC1-fs amino-acid length and allele repeat-count metrics (Ouahmane et al.
    2026; Vrbacka et al. 2025/2026) are strictly exploratory / research-use only
    and are never used as diagnostic clinical risk cutoffs.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from muc_one_span.muc1_fs import Exon2FrameshiftResult

OUAHMANE_EXPLORATORY_CUTOFF_AA = 780  # Exploratory cohort median only; never a diagnostic cutoff.
EXPLORATORY_PROGNOSIS_NOTE = (
    "Exploratory/research-use MUC1-fs metrics (Ouahmane et al. 2026; "
    "Vrbacka et al. 2025/2026); not validated for standalone clinical risk stratification."
)


def reading_frame_shift_label(net_indel_bp: int) -> str:
    """Map a signed indel or VNTR length to ``in_frame``, ``+1_mod3``, or ``+2_mod3``."""
    rem = net_indel_bp % 3
    if rem == 0:
        return "in_frame"
    return "+1_mod3" if rem == 1 else "+2_mod3"


def ptc_status_from_flags(*, has_tail: bool, premature: bool, ptc_in_exon2: bool) -> str:
    """Map Exon-2 PTC translation flags to a structured PTC status string."""
    if has_tail:
        return "canonical_muc1_fs_ptc"
    if premature:
        return "premature_stop_before_canonical_ptc"
    return "non_canonical_exon2_ptc" if ptc_in_exon2 else "no_ptc_in_exon2"


def _mutation_indel_bp(mutation: Mapping[str, Any]) -> int:
    raw = mutation.get("net_indel_bases")
    if isinstance(raw, int) and not isinstance(raw, bool):
        return raw
    shift = mutation.get("event_reading_frame_shift") or mutation.get("reading_frame_shift")
    if shift == "+1_mod3":
        return 1
    return -1 if shift == "+2_mod3" else 0


def reconcile_cis_indels(
    mutations: Sequence[Mapping[str, Any]],
    *,
    reading_frame_shift: str,
    produces_muc1_fs: bool,
) -> dict[str, Any]:
    """Cross-check cis indel deltas against sequence-level Exon-2 reading frame."""
    fs_deltas = [
        _mutation_indel_bp(m)
        for m in mutations
        if m.get("frameshift") or (_mutation_indel_bp(m) % 3 != 0)
    ]
    cis_count = len(fs_deltas)
    cis_net = sum(_mutation_indel_bp(m) for m in mutations)
    concordant = reading_frame_shift_label(cis_net) == reading_frame_shift
    non_plus1 = cis_count >= 2 and all(reading_frame_shift_label(d) != "+1_mod3" for d in fs_deltas)
    comp_fs = bool(
        produces_muc1_fs and reading_frame_shift == "+1_mod3" and non_plus1 and concordant
    )
    return {
        "compound_muc1_fs": comp_fs,
        "compound_frameshift_review": bool(comp_fs or cis_count >= 2),
        "cis_indel_count": cis_count,
        "cis_net_indel_bp": cis_net,
        "cis_frame_concordant": concordant,
    }


def _infer_ptc_status(primary: Mapping[str, Any]) -> str:
    if isinstance(status := primary.get("ptc_status"), str) and status:
        return status
    return ptc_status_from_flags(
        has_tail=bool(primary.get("has_canonical_muc1_fs_tail")),
        premature=bool(primary.get("premature_stop_before_canonical_ptc")),
        ptc_in_exon2=bool(primary.get("ptc_in_exon2")),
    )


def _common_summary_fields(
    primary: Mapping[str, Any] | None,
    *,
    wt_repeats: int | None,
    mut_repeats: int | None,
) -> dict[str, Any]:
    p = primary or {}
    return {
        "reading_frame_shift": p.get("reading_frame_shift", "in_frame"),
        "frameshift_repeat_index": p.get("frameshift_repeat_index"),
        "downstream_frameshifted_repeats": p.get("downstream_frameshifted_repeats", 0),
        "muc1_fs_vntr_aa": p.get("muc1_fs_vntr_aa", 0),
        "muc1_fs_translated_aa": p.get("muc1_fs_translated_aa", 0),
        "post_vntr_fs_tail_aa": p.get("post_vntr_fs_tail_aa", 0),
        "total_vntr_aa": p.get("total_vntr_aa", 0),
        "wt_allele_repeats": wt_repeats,
        "mut_allele_repeats": mut_repeats,
        "mutant_allele_repeats": mut_repeats,
        "ptc_in_exon2": bool(p.get("ptc_in_exon2", False)),
        "ptc_offset_post_vntr_bp": p.get("ptc_offset_post_vntr_bp"),
        "ptc_status": _infer_ptc_status(p) if primary else "no_ptc_in_exon2",
        "premature_stop_before_canonical_ptc": bool(
            p.get("premature_stop_before_canonical_ptc", False)
        ),
        "exploratory_research_use_only": True,
        "exploratory_note": EXPLORATORY_PROGNOSIS_NOTE,
    }


def summarize_diploid_frameshift(
    hap_results: Sequence[Exon2FrameshiftResult],
    record_ids: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Aggregate per-haplotype Exon-2 MUC1-fs results into a sample-level summary.

    Emits the shared cross-repo exploratory MUC1-fs schema including
    ``wt_allele_repeats``, ``mut_allele_repeats``, and ``mutant_allele_repeats``.
    """
    fs_haps = [h for h in hap_results if h.produces_muc1_fs]
    shifted_haps = [h for h in hap_results if h.reading_frame_shift != "in_frame"]
    wt_haps = [h for h in hap_results if h.reading_frame_shift == "in_frame"]
    primary = (fs_haps or shifted_haps or hap_results)[0] if hap_results else None
    mut_repeats = primary.total_vntr_units if (fs_haps or shifted_haps) and primary else None
    wt_repeats = wt_haps[0].total_vntr_units if wt_haps else None
    hap_dicts = [
        {
            **res.to_dict(),
            "haplotype_index": idx + 1,
            **({"record_id": record_ids[idx]} if record_ids and idx < len(record_ids) else {}),
        }
        for idx, res in enumerate(hap_results)
    ]
    return {
        "produces_muc1_fs": bool(fs_haps),
        **_common_summary_fields(
            primary.to_dict() if primary else None,
            wt_repeats=wt_repeats,
            mut_repeats=mut_repeats,
        ),
        "compound_muc1_fs": any(h.compound_muc1_fs for h in hap_results),
        "compound_frameshift_review": any(h.compound_frameshift_review for h in hap_results),
        "haplotypes": hap_dicts,
    }


def _mutation_is_supported(mutation: Mapping[str, Any]) -> bool:
    rs = mutation.get("read_support")
    if isinstance(rs, Mapping) and rs.get("status") == "supported":
        return True
    if mutation.get("vcf_support") is True:
        status = mutation.get("vcf_support_status")
        return status is None or status == "exact_sequence_concordance"
    return False


def _allele_support_profile(acls: Any) -> tuple[bool, bool]:
    """Return ``(has_supported_mutation, all_not_supported_artefacts)`` for an allele."""
    if not isinstance(acls, Mapping):
        return False, False
    raw_muts = acls.get("mutations") or acls.get("mutations_detected")
    if not isinstance(raw_muts, Sequence) or isinstance(raw_muts, (str, bytes)):
        return False, False
    muts = [m for m in raw_muts if isinstance(m, Mapping)]
    if not muts:
        return False, False
    has_supported = any(_mutation_is_supported(m) for m in muts)
    all_not_supported = all(
        isinstance(rs := m.get("read_support"), Mapping)
        and rs.get("status") == "not_supported"
        and m.get("vcf_support") is not True
        for m in muts
    )
    return has_supported, all_not_supported


def summarize_summary_muc1_fs(summary: Mapping[str, Any]) -> dict[str, Any] | None:
    """Build exploratory sample-level MUC1-fs summary from ``summary["classifications"]``.

    Returns ``None`` when no classified allele carries a ``muc1_fs`` block (legacy inputs).
    Never computes or injects diagnostic risk cutoffs.
    """
    classifications = summary.get("classifications")
    if not isinstance(classifications, Mapping):
        return None
    allele_fs: dict[str, dict[str, Any]] = {
        key: dict(acls["muc1_fs"])
        for key in sorted(classifications)
        if isinstance(acls := classifications[key], Mapping)
        and isinstance(acls.get("muc1_fs"), Mapping)
    }
    if not allele_fs:
        return None

    profiles = {key: _allele_support_profile(classifications.get(key)) for key in allele_fs}

    def _prefer(group: list[tuple[str, dict[str, Any]]]) -> list[tuple[str, dict[str, Any]]]:
        return sorted(
            group,
            key=lambda item: (0 if profiles[item[0]][0] else 1, 1 if profiles[item[0]][1] else 0),
        )

    entries = list(allele_fs.items())
    fs_entries = _prefer([(k, d) for k, d in entries if d.get("produces_muc1_fs") is True])
    shifted = _prefer(
        [(k, d) for k, d in entries if d.get("reading_frame_shift", "in_frame") != "in_frame"]
    )
    review = _prefer([(k, d) for k, d in entries if d.get("compound_frameshift_review") is True])
    wt = [(k, d) for k, d in entries if d.get("reading_frame_shift", "in_frame") == "in_frame"]
    primary_key, primary = (fs_entries or shifted or review or _prefer(entries))[0]
    mut_repeats: int | None = primary.get("total_vntr_units") if (fs_entries or shifted) else None
    wt_repeats: int | None = wt[0][1].get("total_vntr_units") if wt else None

    pcls = classifications.get(primary_key)
    raw_m = (
        (pcls.get("mutations") or pcls.get("mutations_detected") or [])
        if isinstance(pcls, Mapping)
        else []
    )
    muts = [m for m in raw_m if isinstance(m, Mapping)] if isinstance(raw_m, Sequence) else []
    cis = reconcile_cis_indels(
        muts,
        reading_frame_shift=str(primary.get("reading_frame_shift", "in_frame")),
        produces_muc1_fs=bool(primary.get("produces_muc1_fs", False)),
    )
    if not muts:
        cis["cis_frame_concordant"] = True
    for k in cis:
        if k in primary:
            cis[k] = primary[k]
    if profiles[primary_key][1]:
        cis["compound_muc1_fs"] = False
        cis["compound_frameshift_review"] = False
    cis["compound_muc1_fs"] = bool(cis["compound_muc1_fs"]) or any(
        bool(d.get("compound_muc1_fs")) for k, d in entries if not profiles[k][1]
    )
    cis["compound_frameshift_review"] = (
        bool(cis["compound_frameshift_review"])
        or cis["compound_muc1_fs"]
        or any(bool(d.get("compound_frameshift_review")) for k, d in entries if not profiles[k][1])
    )
    return {
        "primary_allele": primary_key,
        "produces_muc1_fs": bool(fs_entries),
        **_common_summary_fields(primary, wt_repeats=wt_repeats, mut_repeats=mut_repeats),
        "total_mutant_protein_aa": primary.get("total_mutant_protein_aa"),
        "has_canonical_muc1_fs_tail": bool(primary.get("has_canonical_muc1_fs_tail", False)),
        **cis,
        "alleles": allele_fs,
    }


def exploratory_stratum_780(
    muc1_fs_translated_aa: int | None, produces_muc1_fs: bool
) -> str | None:
    """Return exploratory Ouahmane et al. (2026) ``<=780aa`` / ``>780aa`` stratum.

    Research-use / benchmark evaluation only; never used as a clinical diagnostic cutoff.
    """
    if not produces_muc1_fs or muc1_fs_translated_aa is None:
        return None
    return "<=780aa" if muc1_fs_translated_aa <= OUAHMANE_EXPLORATORY_CUTOFF_AA else ">780aa"
