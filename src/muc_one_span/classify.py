# src/muc_one_span/classify.py
"""Repeat unit classification and mutation detection.

The classification algorithm handles frameshifted sequences by tracking
the cumulative indel offset.  When a repeat contains an insertion or
deletion, subsequent window boundaries are shifted by the net indel
length so that downstream repeats are correctly framed.

For example, a dupC (1bp insertion) at repeat 25 shifts all windows
after repeat 25 by +1bp.  Without correction, every downstream window
would straddle two repeat boundaries and fail to match any known type.
With correction, the windows realign to the true repeat boundaries and
classify correctly.
"""

from __future__ import annotations

import logging

from muc_one_span.classification_summary import (
    _compute_classification_summary as _compute_classification_summary,
)
from muc_one_span.classification_summary import (
    _qual_to_confidence as _qual_to_confidence,
)
from muc_one_span.classify_types import (
    MutationDetected as MutationDetected,
)
from muc_one_span.classify_types import (
    RepeatClassification as RepeatClassification,
)
from muc_one_span.classify_types import (
    RepeatDifference as RepeatDifference,
)
from muc_one_span.classify_types import (
    SequenceClassification as SequenceClassification,
)
from muc_one_span.classify_windows import (
    best_distance_window as _best_distance_window,
)
from muc_one_span.classify_windows import (
    build_closest_result as _build_closest_result,
)
from muc_one_span.classify_windows import (
    closest_repeat_distance as _closest_repeat_distance,
)
from muc_one_span.classify_windows import (
    probe_sizes_generator as _probe_sizes_generator,
)
from muc_one_span.classify_windows import (
    score_next_unit as _score_next_unit,
)
from muc_one_span.config import RepeatDictionary
from muc_one_span.muc1_fs import analyze_classified_allele, reading_frame_shift_label
from muc_one_span.repeat_alignment import (
    _compute_net_indel as _compute_net_indel,
)
from muc_one_span.repeat_alignment import (
    characterize_differences as characterize_differences,
)
from muc_one_span.repeat_alignment import (
    edit_distance as edit_distance,
)
from muc_one_span.settings import DEFAULT_SETTINGS, ClassificationSettings
from muc_one_span.variant_support import (
    validate_mutations_against_vcf as validate_mutations_against_vcf,
)

logger = logging.getLogger(__name__)


def classify_repeat(
    sequence: str,
    repeat_dict: RepeatDictionary,
    *,
    settings: ClassificationSettings | None = None,
) -> dict:
    """Classify a single repeat unit against the known dictionary.

    Args:
        sequence: The 60bp (or near-60bp) repeat sequence.
        repeat_dict: The loaded repeat dictionary.

    Returns:
        Classification result dict with type, match, and (for unknowns)
        closest_match, edit_distance, identity_pct, differences.
    """
    effective = settings or DEFAULT_SETTINGS.classification

    # O(1) exact-match lookup via cached reverse map (sequence -> ID)
    if sequence in repeat_dict.seq_to_id:
        return {"type": repeat_dict.seq_to_id[sequence], "match": "exact", "confidence": 1.0}

    # Check mutation templates (variable-length exact matches)
    if repeat_dict.mutated_sequences and sequence in repeat_dict.mutated_sequences:
        parent_repeat, mut_name = repeat_dict.mutated_sequences[sequence]
        return {
            "type": f"{parent_repeat}:{mut_name}",
            "match": "exact",
            "confidence": 1.0,
            "mutation_name": mut_name,
            "parent_repeat": parent_repeat,
        }

    # No exact match -- find closest by edit distance
    best_id, best_dist = _closest_repeat_distance(sequence, repeat_dict, distance_fn=edit_distance)
    return _build_closest_result(
        sequence,
        best_id,
        best_dist,
        repeat_dict,
        effective,
        characterize_fn=characterize_differences,
    )


_DEFAULT_CLASSIFY_REPEAT = classify_repeat


def _classify_backward(
    sequence: str,
    repeat_dict: RepeatDictionary,
    stop_pos: int,
    *,
    settings: ClassificationSettings | None = None,
) -> list[tuple[dict, int, int]]:
    """Classify repeats from 3' end backward, anchored on after-repeats.

    Returns list of (result, start_pos, end_pos) tuples in forward order.
    Stops when reaching stop_pos or when confidence drops.
    """
    effective = settings or DEFAULT_SETTINGS.classification
    unit_length = repeat_dict.repeat_length_bp
    minimum_size = max(1, int(unit_length * effective.minimum_unit_fraction))
    after_ids = list(reversed(repeat_dict.after_repeat_ids))

    results: list[tuple[dict, int, int]] = []
    pos = len(sequence)

    # First try to match after-repeats from the end
    for expected_id in after_ids:
        if pos - unit_length < stop_pos:
            break
        window = sequence[pos - unit_length : pos]
        if window in repeat_dict.seq_to_id and repeat_dict.seq_to_id[window] == expected_id:
            result = {"type": expected_id, "match": "exact", "confidence": 1.0}
            results.append((result, pos - unit_length, pos))
            pos -= unit_length
        else:
            break

    # Continue backward through canonical region
    while pos - minimum_size > stop_pos:
        remaining_back = pos - stop_pos
        if remaining_back < minimum_size:
            break

        best_result: dict | None = None
        best_size = unit_length
        best_dist: float = float("inf")

        for probe_size in _probe_sizes_generator(unit_length, remaining_back, effective):
            start = pos - probe_size
            if start < stop_pos:
                continue
            window = sequence[start:pos]
            if window in repeat_dict.seq_to_id:
                best_result = {
                    "type": repeat_dict.seq_to_id[window],
                    "match": "exact",
                    "confidence": 1.0,
                }
                best_size = probe_size
                best_dist = 0
                break
            if repeat_dict.mutated_sequences and window in repeat_dict.mutated_sequences:
                parent, mname = repeat_dict.mutated_sequences[window]
                best_result = {
                    "type": f"{parent}:{mname}",
                    "match": "exact",
                    "confidence": 1.0,
                    "mutation_name": mname,
                    "parent_repeat": parent,
                }
                best_size = probe_size
                best_dist = 0
                break

        if best_dist > 0:
            # Edit distance fallback
            window = sequence[max(stop_pos, pos - unit_length) : pos]
            best_result = classify_repeat(window, repeat_dict, settings=effective)
            best_size = len(window)
            best_dist = best_result.get("edit_distance", 999)

        if best_result is None or best_dist > effective.max_fit_edit_distance:
            break

        results.append((best_result, pos - best_size, pos))
        pos -= best_size

    results.reverse()
    return results


def _forward_classify(
    sequence: str,
    repeat_dict: RepeatDictionary,
    unit_length: int,
    max_indel_probe: int | None = None,
    strict_segmentation: bool | None = None,
    *,
    settings: ClassificationSettings | None = None,
) -> tuple[list[dict], list[dict], list[str], int, int]:
    """Classify repeats in a forward pass from 5' to 3'.

    Args:
        sequence: Full consensus sequence.
        repeat_dict: The loaded repeat dictionary.
        unit_length: Expected repeat unit length in bp.
        max_indel_probe: Maximum indel size to probe on either side.

    Returns:
        Tuple of (repeats, mutations, labels, pos, cumulative_offset) where
        *pos* is the position where the forward pass stopped and
        *cumulative_offset* is the total net indel accumulated.
    """
    effective = settings or DEFAULT_SETTINGS.classification
    probe_limit = effective.max_indel_probe if max_indel_probe is None else max_indel_probe
    strict = effective.strict_segmentation if strict_segmentation is None else strict_segmentation
    minimum_size = max(1, int(unit_length * effective.minimum_unit_fraction))
    repeats: list[dict] = []
    mutations: list[dict] = []
    labels: list[str] = []

    pos = 0
    repeat_index = 0
    cumulative_offset = 0

    while pos < len(sequence):
        repeat_index += 1

        remaining = len(sequence) - pos
        if remaining < minimum_size:
            break

        best_result: dict | None = None
        best_dist = float("inf")
        best_window_size = unit_length

        # --- Phase 1: Check ALL probe sizes for exact match ---
        # Track both standard repeat and mutation template exact hits. When both
        # match at the same position (e.g. X vs X:dupA when the next repeat starts
        # with a benign G>A SNP), use a 1-unit lookahead over (unit_i, unit_{i+1})
        # so fewer total indels/downstream edits win.
        exact_found = False
        canonical_result: dict | None = None
        canonical_size: int | None = None
        mutation_result: dict | None = None
        mutation_size: int | None = None

        for probe_size in _probe_sizes_generator(
            unit_length, remaining, effective, max_indel_probe=probe_limit
        ):
            window = sequence[pos : pos + probe_size]
            if (
                mutation_result is None
                and repeat_dict.mutated_sequences
                and window in repeat_dict.mutated_sequences
            ):
                parent, mname = repeat_dict.mutated_sequences[window]
                mutation_result = {
                    "type": f"{parent}:{mname}",
                    "match": "exact",
                    "confidence": 1.0,
                    "mutation_name": mname,
                    "parent_repeat": parent,
                }
                mutation_size = probe_size
            if canonical_result is None and window in repeat_dict.seq_to_id:
                canonical_result = {
                    "type": repeat_dict.seq_to_id[window],
                    "match": "exact",
                    "confidence": 1.0,
                }
                canonical_size = probe_size
            if mutation_result is not None and canonical_result is not None:
                break

        if canonical_result is not None and mutation_result is not None:
            assert canonical_size is not None and mutation_size is not None
            canon_rem = len(sequence) - (pos + canonical_size)
            mut_rem = len(sequence) - (pos + mutation_size)
            if canon_rem == 0:
                best_result, best_window_size = canonical_result, canonical_size
            elif 0 < canon_rem < minimum_size or 0 < mut_rem < minimum_size:
                best_result, best_window_size = mutation_result, mutation_size
            else:
                c_next_indels, c_next_edits = _score_next_unit(
                    sequence,
                    pos + canonical_size,
                    repeat_dict,
                    unit_length,
                    probe_limit,
                    effective,
                    distance_fn=edit_distance,
                    characterize_fn=characterize_differences,
                )
                m_next_indels, m_next_edits = _score_next_unit(
                    sequence,
                    pos + mutation_size,
                    repeat_dict,
                    unit_length,
                    probe_limit,
                    effective,
                    distance_fn=edit_distance,
                    characterize_fn=characterize_differences,
                )
                mut_parent = mutation_result["parent_repeat"]
                m_unit_indels = 1 if mutation_size != len(repeat_dict.repeats[mut_parent]) else 0
                canon_score = (c_next_indels, c_next_edits, 0)
                mut_score = (m_unit_indels + m_next_indels, m_next_edits, 1)
                if canon_score < mut_score:
                    best_result, best_window_size = canonical_result, canonical_size
                else:
                    best_result, best_window_size = mutation_result, mutation_size
            best_dist = 0
            exact_found = True
        elif mutation_result is not None and mutation_size is not None:
            best_result, best_window_size, best_dist, exact_found = (
                mutation_result,
                mutation_size,
                0,
                True,
            )
        elif canonical_result is not None and canonical_size is not None:
            best_result, best_window_size, best_dist, exact_found = (
                canonical_result,
                canonical_size,
                0,
                True,
            )

        # --- Phase 2: Edit distance fallback (only if no exact match) ---
        if not exact_found:
            if classify_repeat is _DEFAULT_CLASSIFY_REPEAT:
                best_id, cand_dist, best_window_size = _best_distance_window(
                    sequence,
                    pos,
                    remaining,
                    repeat_dict,
                    unit_length,
                    probe_limit,
                    effective,
                    distance_fn=edit_distance,
                )
                if best_id:
                    best_dist = cand_dist
                    best_result = _build_closest_result(
                        sequence[pos : pos + best_window_size],
                        best_id,
                        cand_dist,
                        repeat_dict,
                        effective,
                        characterize_fn=characterize_differences,
                    )
            else:
                # Preserve patched classify_repeat call sites in tests/callers.
                if remaining >= unit_length:
                    window = sequence[pos : pos + unit_length]
                    result = classify_repeat(window, repeat_dict, settings=effective)
                    if result is not None:
                        dist = 0 if result["match"] == "exact" else result.get("edit_distance", 999)
                        best_dist = dist
                        best_result = result
                        best_window_size = unit_length

                if best_dist > 0:
                    for probe_size in range(
                        max(unit_length - probe_limit, minimum_size),
                        min(unit_length + probe_limit + 1, remaining + 1),
                    ):
                        if probe_size == unit_length:
                            continue
                        window = sequence[pos : pos + probe_size]
                        result = classify_repeat(window, repeat_dict, settings=effective)
                        if result is None:
                            continue
                        dist = 0 if result["match"] == "exact" else result.get("edit_distance", 999)
                        if dist < best_dist:
                            best_dist = dist
                            best_result = result
                            best_window_size = probe_size
                        if best_dist <= effective.early_stop_edit_distance:
                            break

        if best_result is None:
            raise RuntimeError(
                f"Classification failed: no match found at position {pos} "
                f"(remaining: {remaining} bp, repeat index: {repeat_index})"
            )
        if strict and (
            best_dist > effective.max_fit_edit_distance
            or any(b not in "ACGT" for b in sequence[pos : pos + best_window_size])
        ):
            break
        result = best_result
        advance = best_window_size

        # Track cumulative offset if this window is non-standard size
        if best_window_size != unit_length:
            net_indel = best_window_size - unit_length
            cumulative_offset += net_indel

        result["index"] = repeat_index
        result["start"] = pos
        result["end"] = pos + advance
        result["fit_status"] = (
            "unresolved"
            if best_dist > effective.max_fit_edit_distance
            or any(b not in "ACGT" for b in sequence[pos : pos + advance])
            else "accepted"
        )

        if result["match"] == "exact":
            labels.append(result["type"])
            # Track template-matched mutations in mutations_detected
            if result.get("mutation_name"):
                mname = result["mutation_name"]
                parent_id = result.get("parent_repeat", result["type"])
                net_indel = best_window_size - len(repeat_dict.repeats[result["parent_repeat"]])
                mut_def = repeat_dict.mutations.get(mname, {})
                mutations.append(
                    {
                        "repeat_index": repeat_index,
                        "closest_type": parent_id,
                        "mutation_name": mname,
                        "mutation_type": str(mut_def.get("type", "real")),
                        "template_match": True,
                        "frameshift": net_indel % 3 != 0,
                        "net_indel_bases": net_indel,
                        "reading_frame_shift": reading_frame_shift_label(net_indel),
                    }
                )
        elif result.get("classification") == "mutation":
            # Use MucOneUp nomenclature: "Xm" = repeat X with mutation
            labels.append(f"{result['closest_match']}m")
            net_indel = int(result.get("net_indel_bases", best_window_size - unit_length))
            mutations.append(
                {
                    "repeat_index": repeat_index,
                    "closest_type": result["closest_match"],
                    "mutation_type": "novel",
                    "differences": result["differences"],
                    "frameshift": result.get("frameshift", False),
                    "net_indel_bases": net_indel,
                    "reading_frame_shift": result.get(
                        "reading_frame_shift", reading_frame_shift_label(net_indel)
                    ),
                }
            )
        else:
            # Variant of known type (substitutions only, no indel)
            labels.append(f"?{result.get('closest_match', '?')}")

        repeats.append(result)
        pos += max(advance, 1)  # always advance at least 1 to avoid infinite loop

    return repeats, mutations, labels, pos, cumulative_offset


def classify_sequence(
    sequence: str,
    repeat_dict: RepeatDictionary,
    *,
    strict_segmentation: bool | None = None,
    settings: ClassificationSettings | None = None,
) -> dict:
    """Classify all repeat units in a consensus sequence.

    Uses offset-aware windowing: when a repeat contains an indel, the
    cumulative offset is tracked and subsequent window boundaries are
    shifted accordingly.  This corrects for frameshift propagation --
    a 1bp insertion at repeat 25 would otherwise misalign all downstream
    windows.

    Algorithm:
        1. Start at position 0 with offset = 0
        2. Extract window of ``unit_length + offset`` bases (the mutated
           repeat is longer/shorter than 60bp)
        3. Classify the window
        4. If classification finds indels, compute the net offset and
           accumulate it for subsequent windows
        5. Advance position by ``unit_length + net_indel`` (actual length
           of the repeat in the sequence)
        6. Reset offset to 0 for the next window (each downstream repeat
           is expected to be 60bp again, just starting from the shifted
           position)

    Args:
        sequence: Full consensus sequence (flanking regions should be trimmed).
        repeat_dict: The loaded repeat dictionary.

    Returns:
        Dict with structure string, per-repeat details, and mutation report.
    """
    logger.info("Classifying sequence of %d bp", len(sequence))
    effective = settings or DEFAULT_SETTINGS.classification
    strict = effective.strict_segmentation if strict_segmentation is None else strict_segmentation
    unit_length = repeat_dict.repeat_length_bp

    repeats, mutations, labels, pos, cumulative_offset = _forward_classify(
        sequence, repeat_dict, unit_length, strict_segmentation=strict, settings=effective
    )

    # A variable-length template immediately before an unresolved gap can borrow
    # the gap's first bases (e.g. X followed by a long A insertion looks like dupA).
    # Keep it as an unresolved candidate, not a localized mutation assertion.
    unresolved_candidates = []
    if strict and pos < len(sequence) and repeats and repeats[-1].get("mutation_name"):
        last = repeats.pop()
        labels.pop()
        unresolved_candidates = [m for m in mutations if m["repeat_index"] == last["index"]]
        mutations = [m for m in mutations if m["repeat_index"] != last["index"]]
        cumulative_offset -= last["end"] - last["start"] - unit_length
        pos = last["start"]
    result = _compute_classification_summary(repeats, mutations, labels, cumulative_offset)
    suffix: list[dict] = []
    suffix_start = len(sequence)
    if pos < len(sequence):
        backward = _classify_backward(sequence, repeat_dict, pos, settings=effective)
        for repeat, start, end in reversed(backward):
            if repeat["match"] != "exact" or end != suffix_start:
                break
            suffix.append({**repeat, "start": start, "end": end, "index": None})
            suffix_start = start
        suffix.reverse()
    unresolved = (
        [{"start": pos, "end": suffix_start, "reason": "unresolved_sequence"}]
        if pos < suffix_start
        else []
    )
    unresolved_fit = [r for r in repeats if r.get("fit_status") == "unresolved"]
    uncertain_index = min((r["index"] for r in unresolved_fit), default=len(repeats) + 1)
    for repeat in repeats:
        repeat["localization_status"] = (
            "ambiguous" if repeat["index"] >= uncertain_index else "resolved"
        )
    fs_result = analyze_classified_allele(
        sequence,
        {"repeats": repeats, "mutations_detected": mutations},
        repeat_dict,
    )
    fs_muts = [
        m
        for m in mutations
        if m.get("frameshift")
        or (isinstance(m.get("net_indel_bases"), int) and m["net_indel_bases"] % 3 != 0)
    ]
    non_plus1_cis_to_plus1 = (
        len(fs_muts) >= 2
        and fs_result.reading_frame_shift == "+1_mod3"
        and fs_result.cis_frame_concordant
        and all(
            reading_frame_shift_label(int(m.get("net_indel_bases", 0))) != "+1_mod3"
            for m in fs_muts
        )
    )
    cumulative_indel = 0
    for mutation in sorted(mutations, key=lambda m: int(m.get("repeat_index", 0))):
        delta = int(mutation.get("net_indel_bases", 0))
        cumulative_indel += delta
        event_frame = mutation.get("reading_frame_shift") or reading_frame_shift_label(delta)
        mutation["event_reading_frame_shift"] = event_frame
        mutation["cumulative_net_indel_bases"] = cumulative_indel
        mutation["cumulative_reading_frame_shift"] = reading_frame_shift_label(cumulative_indel)
        mutation["localization_status"] = (
            "ambiguous" if mutation["repeat_index"] >= uncertain_index else "resolved"
        )
        is_fs = bool(mutation.get("frameshift"))
        if is_fs and non_plus1_cis_to_plus1:
            mutation["reading_frame_shift"] = fs_result.reading_frame_shift
            mutation["produces_muc1_fs"] = fs_result.produces_muc1_fs
        else:
            mutation["produces_muc1_fs"] = bool(
                is_fs
                and mutation.get("reading_frame_shift") == "+1_mod3"
                and fs_result.produces_muc1_fs
            )
        mutation["compound_muc1_fs"] = bool(is_fs and fs_result.compound_muc1_fs)
        mutation["compound_frameshift_review"] = bool(
            is_fs and fs_result.compound_frameshift_review
        )
        mutation["premature_stop_before_canonical_ptc"] = bool(
            is_fs and fs_result.premature_stop_before_canonical_ptc
        )
        mutation["ptc_in_exon2"] = fs_result.ptc_in_exon2
        mutation["ptc_offset_post_vntr_bp"] = fs_result.ptc_offset_post_vntr_bp
        mutation["ptc_status"] = fs_result.ptc_status
    result.update(
        {
            "sequence_length": len(sequence),
            "classified_bases": pos,
            "classification_coverage": pos / len(sequence) if sequence else 0.0,
            "unclassified_regions": unresolved,
            "unresolved_candidates": unresolved_candidates,
            "unresolved_regions": [
                *unresolved,
                *[
                    {"start": r["start"], "end": r["end"], "reason": "uncertain_repeat_fit"}
                    for r in unresolved_fit
                ],
            ],
            "segmentation_policy": "strict_experimental" if strict else "candidate_windows",
            "recovered_suffix": suffix,
            "ambiguous_bases": sum(b not in "ACGT" for b in sequence),
            "reconstruction_status": (
                "complete_segmentation"
                if pos == len(sequence) and sequence and not unresolved_fit
                else "ambiguous_reconstruction"
                if sequence
                else "insufficient_evidence"
            ),
            "confidence_semantics": "heuristic_dictionary_fit_not_probability",
            "reading_frame_shift": fs_result.reading_frame_shift,
            "ptc_status": fs_result.ptc_status,
            "compound_muc1_fs": fs_result.compound_muc1_fs,
            "compound_frameshift_review": fs_result.compound_frameshift_review,
            "cis_frame_concordant": fs_result.cis_frame_concordant,
            "muc1_fs": fs_result.to_dict(),
        }
    )
    return result
