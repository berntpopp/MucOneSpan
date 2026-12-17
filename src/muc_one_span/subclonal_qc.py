"""Exploratory subclonal +1 mod 3 QC reporting with exact Clopper-Pearson intervals.

Extracts subclonal mosaic/minor candidates (5-25%, evaluated within a 3-30% window)
from hybrid engine outputs (``run_minor``, ``flank_subclone``, ``unconfirmed_run_site``,
and unconfirmed shadow peaks) and equips each with an exact two-sided 95% Clopper-Pearson
binomial confidence interval via ``muc_one_span.hybrid.stats.clopper_pearson_ci``.

All outputs carry ``exploratory_research_use_only: True`` and never relax the
diagnostic fail-closed ``INCONCLUSIVE`` clinical decision invariant.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Any

from muc_one_span.clinical_gates import (
    depth_assessed,
    depth_gate_failure,
    inherit_allele_muc1_fs,
    is_benign_in_frame,
    mutation_blockers,
)
from muc_one_span.hybrid.stats import clopper_pearson_ci
from muc_one_span.settings import DEFAULT_SETTINGS

SUBCLONAL_VAF_MIN = 0.03
SUBCLONAL_VAF_MAX = 0.30
SUBCLONAL_CI_ALPHA = 0.05
VAF_DECIMALS = 4
_SHADOW_DELTA_UNITS = frozenset({-2, -1, 1})
_SHADOW_REJECTION_REASONS = frozenset({"support_below_threshold", "smear_ambiguous"})
_DEFAULT_UNIT_BP = 60

VALID_SUBCLONAL_SOURCES = frozenset({"run_minor", "flank_subclone", "unconfirmed_run_site"})


def _as_int(value: Any, *, minimum: int = 0) -> int | None:
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    return value if value >= minimum else None


def _as_float(value: Any) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    val = float(value)
    return val if math.isfinite(val) else None


def _repeat_unit_from_site(site: Any, unit_bp: int) -> int | None:
    if (
        unit_bp <= 0
        or isinstance(site, (str, bytes))
        or not isinstance(site, Sequence)
        or len(site) < 2
    ):
        return None
    kind, pos = site[0], site[1]
    pos_i = _as_int(pos, minimum=0)
    if not isinstance(kind, str) or pos_i is None:
        return None
    idx = pos_i - 1 if kind == "ins" and pos_i > 0 else pos_i
    return idx // unit_bp + 1


def _extract_repeat_unit(rec: Mapping[str, Any], unit_bp: int) -> int | None:
    for key in ("repeat_unit_1based", "repeat", "repeat_index", "unit"):
        if (val := _as_int(rec.get(key), minimum=1)) is not None:
            return val
    if (from_site := _repeat_unit_from_site(rec.get("site"), unit_bp)) is not None:
        return from_site
    if unit_bp > 0 and (pos_i := _as_int(rec.get("pos"), minimum=0)) is not None:
        return pos_i // unit_bp + 1
    sites = rec.get("sites")
    if isinstance(sites, Sequence) and not isinstance(sites, (str, bytes)):
        for item in sites:
            if isinstance(item, Mapping):
                if (nested := _extract_repeat_unit(item, unit_bp)) is not None:
                    return nested
            elif (from_item := _repeat_unit_from_site(item, unit_bp)) is not None:
                return from_item
    return None


def _is_plus1_mod3(rec: Mapping[str, Any]) -> bool:
    """Return True when the record is compatible with a +1 mod 3 frameshift candidate."""
    if rec.get("observation") == "in_run":
        return True
    if isinstance(rfs := rec.get("reading_frame_shift"), str):
        return rfs == "+1_mod3"
    if rec.get("frameshift") is False:
        return False
    site = rec.get("site")
    kind = (
        site[0]
        if (
            isinstance(site, Sequence)
            and not isinstance(site, (str, bytes))
            and len(site) >= 1
            and isinstance(site[0], str)
        )
        else rec.get("kind")
    )
    major, minor = rec.get("major"), rec.get("minor")
    if (maj_i := _as_int(major, minimum=0)) is not None and (
        min_i := _as_int(minor, minimum=0)
    ) is not None:
        return (min_i - maj_i) % 3 == 1
    if isinstance(major, str) and isinstance(minor, str):
        if kind == "col" and major != "-" and minor != "-" and len(major) == len(minor):
            return False
        len_maj = 0 if major == "-" else len(major)
        len_min = 0 if minor == "-" else len(minor)
        return (len_min - len_maj) % 3 == 1
    ref, alt = rec.get("ref"), rec.get("alt")
    if isinstance(ref, str) and isinstance(alt, str):
        if ref != "-" and alt != "-" and len(ref) == len(alt):
            return False
        len_ref = 0 if ref == "-" else len(ref)
        len_alt = 0 if alt == "-" else len(alt)
        return (len_alt - len_ref) % 3 == 1
    return True


def _normalize_source(raw_source: str, rec: Mapping[str, Any]) -> str | None:
    if rec.get("flank_subclone") is True or raw_source == "flank_subclone":
        return "flank_subclone"
    if raw_source in ("run_minor", "unconfirmed_run_minor"):
        return "run_minor"
    if raw_source in ("unconfirmed_run_site", "run_excess"):
        return "unconfirmed_run_site"
    if raw_source in ("unconfirmed_single_site", "unconfirmed_strand_biased_site", "single_event"):
        has_share = rec.get("share") is not None or rec.get("share_lower_bound") is not None
        return "run_minor" if has_share else "unconfirmed_run_site"
    if not raw_source:
        has_share = rec.get("share") is not None or rec.get("share_lower_bound") is not None
        return "run_minor" if has_share else "unconfirmed_run_site"
    return None


def _build_candidate(
    *,
    source: str,
    allele: str | None,
    repeat_unit_1based: int | None,
    plus_reads: int | None,
    minus_reads: int | None,
    minor_reads: int | None,
    total_reads: int | None,
    stutter_deconvolved_share: float | None,
) -> dict[str, Any] | None:
    if minor_reads is None or total_reads is None or total_reads <= 0:
        return None
    if not (0 < minor_reads <= total_reads):
        return None
    raw_vaf = minor_reads / total_reads
    share_r = (
        round(stutter_deconvolved_share, VAF_DECIMALS)
        if stutter_deconvolved_share is not None
        else None
    )
    in_raw_window = SUBCLONAL_VAF_MIN <= raw_vaf <= SUBCLONAL_VAF_MAX
    in_share_window = (
        stutter_deconvolved_share is not None
        and SUBCLONAL_VAF_MIN <= stutter_deconvolved_share <= SUBCLONAL_VAF_MAX
        and raw_vaf <= SUBCLONAL_VAF_MAX
    )
    if not (in_raw_window or in_share_window):
        return None
    ci_low, ci_high = clopper_pearson_ci(minor_reads, total_reads, alpha=SUBCLONAL_CI_ALPHA)
    vaf_point = round(raw_vaf, VAF_DECIMALS)
    ci_low_r = min(vaf_point, round(min(raw_vaf, ci_low), VAF_DECIMALS))
    ci_high_r = max(vaf_point, round(max(raw_vaf, ci_high), VAF_DECIMALS))
    return {
        "source": source,
        "allele": allele,
        "repeat_unit_1based": repeat_unit_1based,
        "plus_reads": plus_reads,
        "minus_reads": minus_reads,
        "minor_reads": minor_reads,
        "total_reads": total_reads,
        "stutter_deconvolved_share": share_r,
        "vaf_point_estimate": vaf_point,
        "vaf_ci95_low": ci_low_r,
        "vaf_ci95_high": ci_high_r,
        "exploratory_research_use_only": True,
    }


def _extract_from_unresolved_site(
    rec: Mapping[str, Any],
    *,
    unit_bp: int,
    default_allele: str | None = None,
    skip_single_event: bool = False,
) -> dict[str, Any] | None:
    raw_source = str(rec.get("source") or rec.get("basis") or "")
    if skip_single_event and raw_source == "single_event":
        return None
    source = _normalize_source(raw_source, rec)
    if source is None or not _is_plus1_mod3(rec):
        return None
    plus_reads = _as_int(rec.get("plus_reads"), minimum=0)
    minus_reads = _as_int(rec.get("minus_reads"), minimum=0)
    total_reads = _as_int(rec.get("total_reads"), minimum=1)
    if total_reads is None:
        total_reads = _as_int(rec.get("n"), minimum=1)
    if total_reads is None:
        return None
    minor_reads = _as_int(rec.get("minor_reads"), minimum=0)
    if minor_reads is None:
        minor_reads = _as_int(rec.get("alt"), minimum=0)
    if minor_reads is None and plus_reads is not None and minus_reads is not None:
        minor_reads = plus_reads + minus_reads
    if minor_reads is None and (af := _as_float(rec.get("af"))) is not None and 0.0 <= af <= 1.0:
        minor_reads = min(total_reads, round(af * total_reads))
    share = _as_float(rec.get("stutter_deconvolved_share"))
    if share is None:
        share = _as_float(rec.get("share"))
    allele_raw = rec.get("allele")
    allele = str(allele_raw) if isinstance(allele_raw, str) and allele_raw else default_allele
    return _build_candidate(
        source=source,
        allele=allele,
        repeat_unit_1based=_extract_repeat_unit(rec, unit_bp),
        plus_reads=plus_reads,
        minus_reads=minus_reads,
        minor_reads=minor_reads,
        total_reads=total_reads,
        stutter_deconvolved_share=share,
    )


def _distinct_alleles(alleles: Mapping[str, Any]) -> list[tuple[str, int, int]]:
    """Return ``(allele_key, length, spanning_or_reads)`` for non-duplicate alleles."""
    out: list[tuple[str, int, int]] = []
    for key in sorted(alleles):
        info = alleles.get(key)
        if not isinstance(info, Mapping) or info.get("candidate_duplicate_of"):
            continue
        length = _as_int(info.get("length"), minimum=1)
        reads = _as_int(info.get("spanning_reads"), minimum=1)
        if reads is None:
            reads = _as_int(info.get("reads"), minimum=1)
        if length is not None and reads is not None:
            out.append((str(key), length, reads))
    return out


def _infer_parent_for_peak(
    rec: Mapping[str, Any],
    distinct: Sequence[tuple[str, int, int]],
    spanning_total: int | None,
) -> tuple[str | None, int | None, bool]:
    """Return ``(allele, parent_support, is_shadow)`` from parent-length matching."""
    explicit_parent_units = _as_int(rec.get("parent_units"), minimum=1)
    peak_units = _as_int(rec.get("units"), minimum=1)
    delta_units = rec.get("delta_units")
    delta_int = (
        delta_units if isinstance(delta_units, int) and not isinstance(delta_units, bool) else None
    )
    if explicit_parent_units is not None:
        matched = [item for item in distinct if item[1] == explicit_parent_units]
        is_shadow = delta_int in _SHADOW_DELTA_UNITS or (
            peak_units is not None and (peak_units - explicit_parent_units) in _SHADOW_DELTA_UNITS
        )
    elif peak_units is not None:
        matched = [item for item in distinct if (peak_units - item[1]) in _SHADOW_DELTA_UNITS]
        is_shadow = bool(matched)
    else:
        matched = []
        is_shadow = False

    if len(matched) == 1:
        return matched[0][0], matched[0][2], is_shadow
    if matched and len({item[1] for item in matched}) == 1:
        return None, sum(item[2] for item in matched), is_shadow
    if matched and spanning_total is not None:
        return None, spanning_total, is_shadow
    return None, None, is_shadow


def _extract_from_rejected_peak(
    rec: Mapping[str, Any],
    *,
    unit_bp: int,
    distinct_alleles: Sequence[tuple[str, int, int]],
    spanning_total: int | None,
) -> dict[str, Any] | None:
    is_flank = rec.get("flank_subclone") is True or rec.get("reason") == "flank_subclone"
    is_shadow_reason = rec.get("reason") in _SHADOW_REJECTION_REASONS
    if not is_flank and not is_shadow_reason:
        return None
    if not _is_plus1_mod3(rec):
        return None

    plus_reads = _as_int(rec.get("plus_reads"), minimum=0)
    minus_reads = _as_int(rec.get("minus_reads"), minimum=0)
    minor_reads = _as_int(rec.get("minor_reads"), minimum=0)
    if minor_reads is None:
        minor_reads = _as_int(rec.get("support"), minimum=0)
    if minor_reads is None and plus_reads is not None and minus_reads is not None:
        minor_reads = plus_reads + minus_reads
    if minor_reads is None:
        return None

    inferred_allele, inferred_parent_support, is_shadow = _infer_parent_for_peak(
        rec, distinct_alleles, spanning_total
    )
    if not is_flank and not is_shadow:
        return None

    total_reads = _as_int(rec.get("total_reads"), minimum=1)
    if total_reads is None:
        total_reads = _as_int(rec.get("n"), minimum=1)
    if total_reads is None:
        parent_support = _as_int(rec.get("parent_support"), minimum=1)
        if parent_support is not None:
            total_reads = parent_support + minor_reads
        elif inferred_parent_support is not None:
            if (
                spanning_total is not None
                and inferred_parent_support == spanning_total
                and spanning_total >= minor_reads
            ):
                total_reads = spanning_total
            else:
                total_reads = inferred_parent_support + minor_reads

    share = _as_float(rec.get("stutter_deconvolved_share"))
    if share is None:
        share = _as_float(rec.get("share"))
    if (
        share is None
        and isinstance(sites := rec.get("sites"), Sequence)
        and not isinstance(sites, (str, bytes))
    ):
        for item in sites:
            if isinstance(item, Mapping):
                share = _as_float(item.get("stutter_deconvolved_share")) or _as_float(
                    item.get("share")
                )
                if share is not None:
                    break
    allele_raw = rec.get("allele")
    allele = str(allele_raw) if isinstance(allele_raw, str) and allele_raw else inferred_allele
    return _build_candidate(
        source="flank_subclone",
        allele=allele,
        repeat_unit_1based=_extract_repeat_unit(rec, unit_bp),
        plus_reads=plus_reads,
        minus_reads=minus_reads,
        minor_reads=minor_reads,
        total_reads=total_reads,
        stutter_deconvolved_share=share,
    )


def _extract_from_classification_mutation(
    allele_key: str, mut: Mapping[str, Any]
) -> dict[str, Any] | None:
    rs = mut.get("read_support")
    if not isinstance(rs, Mapping):
        return None
    if rs.get("status") not in ("not_supported", "discordant"):
        return None
    if mut.get("frameshift") is not True:
        return None
    if isinstance(rfs := mut.get("reading_frame_shift"), str) and rfs != "+1_mod3":
        return None
    minor_reads = _as_int(rs.get("alt"), minimum=0)
    total_reads = _as_int(rs.get("n"), minimum=1)
    repeat_unit = _as_int(mut.get("repeat_index"), minimum=1)
    return _build_candidate(
        source="unconfirmed_run_site",
        allele=allele_key,
        repeat_unit_1based=repeat_unit,
        plus_reads=_as_int(rs.get("plus_reads"), minimum=0),
        minus_reads=_as_int(rs.get("minus_reads"), minimum=0),
        minor_reads=minor_reads,
        total_reads=total_reads,
        stutter_deconvolved_share=None,
    )


def _normalize_existing(existing: Mapping[str, Any]) -> dict[str, Any] | None:
    raw_cands = existing.get("candidates")
    if not isinstance(raw_cands, Sequence) or isinstance(raw_cands, (str, bytes)):
        return None
    cands: list[dict[str, Any]] = []
    for item in raw_cands:
        if not isinstance(item, Mapping):
            continue
        entry = dict(item)
        k = _as_int(entry.get("minor_reads"), minimum=0)
        n = _as_int(entry.get("total_reads"), minimum=1)
        if (
            k is not None
            and n is not None
            and k <= n
            and ("vaf_ci95_low" not in entry or "vaf_ci95_high" not in entry)
        ):
            raw_vaf = k / n
            ci_low, ci_high = clopper_pearson_ci(k, n, alpha=SUBCLONAL_CI_ALPHA)
            vaf_point = round(raw_vaf, VAF_DECIMALS)
            entry.setdefault("vaf_point_estimate", vaf_point)
            entry["vaf_ci95_low"] = min(vaf_point, round(min(raw_vaf, ci_low), VAF_DECIMALS))
            entry["vaf_ci95_high"] = max(vaf_point, round(max(raw_vaf, ci_high), VAF_DECIMALS))
        entry["exploratory_research_use_only"] = True
        cands.append(entry)
    if not cands:
        return None
    return {
        "exploratory_research_use_only": True,
        "candidates": cands,
    }


def _legacy_min_total_reads(summary: Mapping[str, Any]) -> int:
    config = summary.get("configuration")
    settings = config.get("settings") if isinstance(config, Mapping) else None
    cd = settings.get("clinical_decision") if isinstance(settings, Mapping) else None
    if isinstance(cd, Mapping):
        val = cd.get("legacy_min_total_reads")
        if isinstance(val, int) and not isinstance(val, bool) and val >= 0:
            return val
    return DEFAULT_SETTINGS.clinical_decision.legacy_min_total_reads


def _has_confirmed_pathogenic_mutation(summary: Mapping[str, Any]) -> bool:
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


def extract_subclonal_qc(summary: Mapping[str, Any]) -> dict[str, Any] | None:
    """Build exploratory ``subclonal_qc`` payload from a summary dict, or ``None``."""
    if _has_confirmed_pathogenic_mutation(summary):
        return None
    existing = summary.get("subclonal_qc")
    if isinstance(existing, Mapping):
        return _normalize_existing(existing)

    hybrid = summary.get("hybrid")
    hybrid_map: Mapping[str, Any] = hybrid if isinstance(hybrid, Mapping) else {}
    alleles = summary.get("alleles")
    alleles_map: Mapping[str, Any] = alleles if isinstance(alleles, Mapping) else {}
    classifications = summary.get("classifications")
    cls_map: Mapping[str, Any] = classifications if isinstance(classifications, Mapping) else {}

    unit_bp = _as_int(hybrid_map.get("unit_bp"), minimum=1) or _DEFAULT_UNIT_BP
    split_bases = hybrid_map.get("split_bases")
    skip_single_event = (
        isinstance(split_bases, Sequence)
        and not isinstance(split_bases, (str, bytes))
        and list(split_bases) == ["single_event"]
    )
    read_cats = hybrid_map.get("read_categories")
    spanning_total = (
        _as_int(read_cats.get("spanning"), minimum=1) if isinstance(read_cats, Mapping) else None
    )
    distinct = _distinct_alleles(alleles_map)

    candidates: list[dict[str, Any]] = []
    unresolved_sites = hybrid_map.get("unresolved_sites")
    if isinstance(unresolved_sites, Sequence) and not isinstance(unresolved_sites, (str, bytes)):
        for site_rec in unresolved_sites:
            if isinstance(site_rec, Mapping) and (
                cand := _extract_from_unresolved_site(
                    site_rec, unit_bp=unit_bp, skip_single_event=skip_single_event
                )
            ):
                candidates.append(cand)

    rejected_peaks = hybrid_map.get("rejected_peaks")
    if not isinstance(rejected_peaks, Sequence) or isinstance(rejected_peaks, (str, bytes)):
        length_model = hybrid_map.get("length_model")
        rejected_peaks = length_model.get("rejected") if isinstance(length_model, Mapping) else None
    if isinstance(rejected_peaks, Sequence) and not isinstance(rejected_peaks, (str, bytes)):
        for peak in rejected_peaks:
            if isinstance(peak, Mapping) and (
                cand := _extract_from_rejected_peak(
                    peak,
                    unit_bp=unit_bp,
                    distinct_alleles=distinct,
                    spanning_total=spanning_total,
                )
            ):
                candidates.append(cand)

    for akey in sorted(alleles_map):
        a_info = alleles_map.get(akey)
        if not isinstance(a_info, Mapping) or a_info.get("candidate_duplicate_of"):
            continue
        for field_name in ("unresolved_sites", "residual_sites", "heterozygous_sites"):
            sites = a_info.get(field_name)
            if isinstance(sites, Sequence) and not isinstance(sites, (str, bytes)):
                for site_rec in sites:
                    if isinstance(site_rec, Mapping) and (
                        cand := _extract_from_unresolved_site(
                            site_rec,
                            unit_bp=unit_bp,
                            default_allele=str(akey),
                            skip_single_event=skip_single_event,
                        )
                    ):
                        candidates.append(cand)

    for akey in sorted(cls_map):
        acls = cls_map.get(akey)
        if not isinstance(acls, Mapping):
            continue
        cls_unresolved = acls.get("unresolved_sites")
        if isinstance(cls_unresolved, Sequence) and not isinstance(cls_unresolved, (str, bytes)):
            for site_rec in cls_unresolved:
                if isinstance(site_rec, Mapping) and (
                    cand := _extract_from_unresolved_site(
                        site_rec,
                        unit_bp=unit_bp,
                        default_allele=str(akey),
                        skip_single_event=skip_single_event,
                    )
                ):
                    candidates.append(cand)
        muts = acls.get("mutations") or acls.get("mutations_detected")
        if isinstance(muts, Sequence) and not isinstance(muts, (str, bytes)):
            for mut in muts:
                if isinstance(mut, Mapping) and (
                    cand := _extract_from_classification_mutation(str(akey), mut)
                ):
                    candidates.append(cand)

    by_base: dict[tuple[Any, ...], dict[str | None, dict[str, Any]]] = {}
    for cand in candidates:
        base_key = (
            cand["source"],
            cand["repeat_unit_1based"],
            cand["minor_reads"],
            cand["total_reads"],
        )
        bucket = by_base.setdefault(base_key, {})
        bucket.setdefault(cand["allele"], cand)

    deduped: list[dict[str, Any]] = []
    for bucket in by_base.values():
        has_named = any(k is not None for k in bucket)
        for allele_k, cand in bucket.items():
            if allele_k is None and has_named:
                continue
            deduped.append(cand)

    if not deduped:
        return None
    deduped.sort(
        key=lambda c: (
            -c["vaf_point_estimate"],
            c["source"],
            c["allele"] or "",
            c["repeat_unit_1based"] or 0,
        )
    )
    return {
        "exploratory_research_use_only": True,
        "candidates": deduped,
    }


build_subclonal_qc = extract_subclonal_qc


def subclonal_qc_reasons(subclonal_qc: Mapping[str, Any] | None) -> list[str]:
    """Format fail-closed INCONCLUSIVE gate reasons for extracted subclonal QC candidates."""
    if not isinstance(subclonal_qc, Mapping):
        return []
    candidates = subclonal_qc.get("candidates")
    if not isinstance(candidates, Sequence) or isinstance(candidates, (str, bytes)):
        return []
    reasons: list[str] = []
    for cand in candidates:
        if not isinstance(cand, Mapping):
            continue
        source = cand.get("source", "subclonal_candidate")
        allele = cand.get("allele")
        repeat = cand.get("repeat_unit_1based")
        plus_reads = cand.get("plus_reads")
        minus_reads = cand.get("minus_reads")
        k = cand.get("minor_reads")
        n = cand.get("total_reads")
        share = _as_float(cand.get("stutter_deconvolved_share"))
        vaf = _as_float(cand.get("vaf_point_estimate"))
        lo = _as_float(cand.get("vaf_ci95_low"))
        hi = _as_float(cand.get("vaf_ci95_high"))

        loc = f"{allele}, " if isinstance(allele, str) and allele else ""
        rep = f"repeat {repeat}, " if repeat is not None else ""
        strand = (
            f" (+:{plus_reads}/-:{minus_reads})"
            if plus_reads is not None and minus_reads is not None
            else ""
        )
        counts = f"{k}/{n}{strand}" if k is not None and n is not None else "counts unavailable"
        ci_txt = (
            f"VAF {vaf:.4f} (95% Clopper-Pearson CI {lo:.4f}-{hi:.4f}"
            if vaf is not None and lo is not None and hi is not None
            else "VAF unavailable ("
        )
        share_txt = f"; stutter-deconvolved share {share:.4f}" if share is not None else ""
        reasons.append(
            f"Exploratory (research-use only) subclonal +1 mod 3 candidate "
            f"[{source}; {loc}{rep}{counts}]: {ci_txt}{share_txt}); "
            "diagnostic call remains fail-closed INCONCLUSIVE."
        )
    return reasons
