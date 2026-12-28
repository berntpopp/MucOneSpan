"""Window probing, distance selection, and lookahead helpers for repeat classification."""

from __future__ import annotations

from collections.abc import Callable

from muc_one_span.config import RepeatDictionary
from muc_one_span.muc1_fs import reading_frame_shift_label
from muc_one_span.repeat_alignment import (
    _compute_net_indel,
    characterize_differences,
    edit_distance,
)
from muc_one_span.settings import ClassificationSettings


def probe_sizes_generator(
    unit_length: int,
    remaining: int,
    settings: ClassificationSettings,
    *,
    max_indel_probe: int | None = None,
) -> list[int]:
    """Generate probe sizes: canonical first, then small-to-large."""
    probe_limit = settings.max_indel_probe if max_indel_probe is None else max_indel_probe
    sizes = [min(unit_length, remaining)]
    for ps in range(
        max(unit_length - probe_limit, max(1, int(unit_length * settings.minimum_unit_fraction))),
        min(unit_length + probe_limit + 1, remaining + 1),
    ):
        if ps != unit_length:
            sizes.append(ps)
    return sizes


def closest_repeat_distance(
    sequence: str,
    repeat_dict: RepeatDictionary,
    *,
    distance_fn: Callable[[str, str], int] = edit_distance,
) -> tuple[str, int]:
    """Return ``(best_id, best_dist)`` by edit distance, or ``("", 0)`` if empty."""
    best_id = ""
    best_dist: int | float = float("inf")
    for repeat_id, ref_seq in repeat_dict.repeats.items():
        dist = distance_fn(ref_seq, sequence)
        if dist < best_dist:
            best_dist = dist
            best_id = repeat_id
    return best_id, int(best_dist) if best_id else 0


def build_closest_result(
    sequence: str,
    best_id: str,
    best_dist: int,
    repeat_dict: RepeatDictionary,
    effective: ClassificationSettings,
    *,
    characterize_fn: Callable[[str, str], list[dict]] = characterize_differences,
) -> dict:
    """Build the full classification dict for the winning closest repeat match."""
    ref_seq = repeat_dict.repeats[best_id]
    diffs = characterize_fn(ref_seq, sequence)
    max_len = max(len(ref_seq), len(sequence))
    identity_pct = round((1 - best_dist / max_len) * 100, 1) if max_len > 0 else 0.0
    has_indels = any(d["type"] in ("insertion", "deletion") for d in diffs)
    net_indel_bases = _compute_net_indel(diffs)
    is_frameshift = has_indels and (net_indel_bases % 3 != 0)

    result: dict = {
        "type": "unknown",
        "match": "closest",
        "closest_match": best_id,
        "edit_distance": best_dist,
        "identity_pct": identity_pct,
        "confidence": identity_pct / 100,
        "differences": diffs,
        "net_indel_bases": net_indel_bases,
    }
    if has_indels:
        result["classification"] = "mutation"
        result["frameshift"] = is_frameshift
        result["reading_frame_shift"] = reading_frame_shift_label(net_indel_bases)
    else:
        result["classification"] = (
            "novel_repeat" if best_dist > effective.novel_repeat_edit_distance else "variant"
        )
    return result


def best_distance_window(
    sequence: str,
    pos: int,
    remaining: int,
    repeat_dict: RepeatDictionary,
    unit_length: int,
    probe_limit: int,
    effective: ClassificationSettings,
    *,
    distance_fn: Callable[[str, str], int] = edit_distance,
) -> tuple[str, int, int]:
    """Find ``(best_id, best_dist, best_window_size)`` by edit distance alone."""
    minimum_size = max(1, int(unit_length * effective.minimum_unit_fraction))
    best_id = ""
    best_dist: int | float = float("inf")
    best_window_size = unit_length

    if remaining >= unit_length:
        cand_id, cand_dist = closest_repeat_distance(
            sequence[pos : pos + unit_length], repeat_dict, distance_fn=distance_fn
        )
        if cand_id:
            best_id, best_dist, best_window_size = cand_id, cand_dist, unit_length

    if best_dist > 0:
        for probe_size in range(
            max(unit_length - probe_limit, minimum_size),
            min(unit_length + probe_limit + 1, remaining + 1),
        ):
            if probe_size == unit_length:
                continue
            cand_id, cand_dist = closest_repeat_distance(
                sequence[pos : pos + probe_size], repeat_dict, distance_fn=distance_fn
            )
            if cand_id and cand_dist < best_dist:
                best_id, best_dist, best_window_size = cand_id, cand_dist, probe_size
            if best_dist <= effective.early_stop_edit_distance:
                break

    return best_id, int(best_dist) if best_id else 999, best_window_size


def _count_indel_events(diffs: list[dict]) -> int:
    """Count contiguous insertion or deletion runs as 1 indel event each."""
    events = 0
    prev_type: str | None = None
    prev_pos: int | None = None
    for diff in diffs:
        dtype = diff["type"]
        pos = int(diff["pos"])
        if dtype == "insertion":
            if prev_type != "insertion" or pos != prev_pos:
                events += 1
            prev_type, prev_pos = dtype, pos
        elif dtype == "deletion":
            if prev_type != "deletion" or prev_pos is None or pos != prev_pos + 1:
                events += 1
            prev_type, prev_pos = dtype, pos
        else:
            prev_type, prev_pos = None, None
    return events


def _score_partial_prefix(
    tail: str,
    repeat_dict: RepeatDictionary,
    *,
    distance_fn: Callable[[str, str], int] = edit_distance,
    characterize_fn: Callable[[str, str], list[dict]] = characterize_differences,
) -> tuple[int, int] | None:
    """Score a truncated 3' tail against repeat prefixes ``ref[:len(tail)]``."""
    tail_len = len(tail)
    prefix_id = ""
    prefix_dist: int | float = float("inf")
    for repeat_id, ref_seq in repeat_dict.repeats.items():
        dist = distance_fn(ref_seq[:tail_len], tail)
        if dist < prefix_dist:
            prefix_dist = dist
            prefix_id = repeat_id
    if not prefix_id:
        return None
    prefix_diffs = characterize_fn(repeat_dict.repeats[prefix_id][:tail_len], tail)
    return _count_indel_events(prefix_diffs), int(prefix_dist)


def score_next_unit(
    sequence: str,
    next_pos: int,
    repeat_dict: RepeatDictionary,
    unit_length: int,
    probe_limit: int,
    effective: ClassificationSettings,
    *,
    distance_fn: Callable[[str, str], int] = edit_distance,
    characterize_fn: Callable[[str, str], list[dict]] = characterize_differences,
) -> tuple[int, int]:
    """Score the unit immediately following a Phase 1 collision as ``(indels, edits)``."""
    next_rem = len(sequence) - next_pos
    minimum_size = max(1, int(unit_length * effective.minimum_unit_fraction))
    if next_rem == 0:
        return 0, 0
    if next_rem < minimum_size:
        prefix_score = _score_partial_prefix(
            sequence[next_pos:],
            repeat_dict,
            distance_fn=distance_fn,
            characterize_fn=characterize_fn,
        )
        return prefix_score if prefix_score is not None else (1, next_rem)

    mut_score: tuple[int, int] | None = None
    for probe_size in probe_sizes_generator(
        unit_length, next_rem, effective, max_indel_probe=probe_limit
    ):
        window = sequence[next_pos : next_pos + probe_size]
        if window in repeat_dict.seq_to_id:
            return 0, 0
        if (
            mut_score is None
            and repeat_dict.mutated_sequences
            and window in repeat_dict.mutated_sequences
        ):
            parent, _ = repeat_dict.mutated_sequences[window]
            mut_score = (1 if probe_size != len(repeat_dict.repeats[parent]) else 0, 0)
    if mut_score is not None:
        return mut_score

    best_id, best_dist, best_size = best_distance_window(
        sequence,
        next_pos,
        next_rem,
        repeat_dict,
        unit_length,
        probe_limit,
        effective,
        distance_fn=distance_fn,
    )
    best_score: tuple[int, int] | None = None
    if best_id:
        diffs = characterize_fn(
            repeat_dict.repeats[best_id], sequence[next_pos : next_pos + best_size]
        )
        best_score = (_count_indel_events(diffs), best_dist)

    if next_rem < unit_length:
        prefix_score = _score_partial_prefix(
            sequence[next_pos:],
            repeat_dict,
            distance_fn=distance_fn,
            characterize_fn=characterize_fn,
        )
        if prefix_score is not None and (best_score is None or prefix_score < best_score):
            best_score = prefix_score

    if best_score is None:
        return 1, next_rem
    return best_score
