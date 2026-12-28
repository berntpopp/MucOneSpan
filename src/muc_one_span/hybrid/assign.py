"""S5/S6: ladder-flanked allele references and edit-distance competition for every read.

``assign_flank_bp``/``assign_margin``/``assign_max_error_rate``/``min_fragment_bp`` are
validated ``HybridSettings`` fields (``muc_one_span.settings``); nothing here hardcodes a
threshold and no parameter has a default, so callers always pass the values of the
settings they run with.
"""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from functools import partial

from muc_one_span.config import RepeatDictionary
from muc_one_span.hybrid.align import edit_distance_infix, project, rc
from muc_one_span.hybrid.spans import ReadRecord
from muc_one_span.settings import HybridSettings

OFF_TARGET = "off_target"
UNDECIDED = "undecided"
_ASSIGN_PARALLEL_MIN_READS = 32
_TRIM_PARALLEL_MIN_READS = 16


def actual_left_flank_bp(rd: RepeatDictionary, flank_bp: int) -> int:
    """Actual left-flank length embedded by :func:`hybrid_references` for ``rd``."""
    return min(flank_bp, len(rd.flanking_left)) if flank_bp > 0 else 0


def hybrid_references(
    drafts: dict[str, str],
    rd: RepeatDictionary,
    flank_bp: int,
) -> dict[str, str]:
    """Wrap each motif1..motif9 draft in the ladder's hg38 flanks.

    ``flank_bp`` has no default: callers pass ``HybridSettings.assign_flank_bp``.
    """
    left = rd.flanking_left[-flank_bp:] if flank_bp > 0 else ""
    right = rd.flanking_right[:flank_bp] if flank_bp > 0 else ""
    return {name: left + seq + right for name, seq in drafts.items()}


@dataclass(frozen=True)
class Assignment:
    """Outcome for one read: an allele name, ``undecided``, or ``off_target``."""

    allele: str | None
    margin: int
    distances: dict[str, int]
    oriented: str


def assign_read(seq: str, refs: dict[str, str], margin: int, max_error_rate: float) -> Assignment:
    """Assign seq to the reference with the smallest infix edit distance, if clearly best.

    Returns ``allele=None`` when the margin is too small, and ``allele="off_target"`` when
    even the best reference needs more than ``max_error_rate * len(seq)`` edits. A single
    reference (homozygous sample) is assigned subject to the same off-target guard.

    ``margin`` and ``max_error_rate`` have no default: callers source them from
    ``HybridSettings.assign_margin``/``assign_max_error_rate`` (never a hidden literal).
    """
    if not refs:
        raise ValueError("no reference to assign against")
    # Any reference needing more than max_edits + margin edits can neither be on-target
    # nor narrow an on-target winner's margin below ``margin``; capping k lets edlib
    # abort early on off-target reads without changing any assignment decision.
    cap = int(max_error_rate * len(seq)) + max(0, margin)
    seq_len = len(seq)
    best: Assignment | None = None
    best_min = cap + 2
    for oriented in (seq, rc(seq)):
        dist: dict[str, int] = {}
        for name, ref in refs.items():
            # Infix edit distance is at least len(query) - len(target), so queries longer
            # than len(ref) + cap can never match within k=cap edits.
            if seq_len > len(ref) + cap:
                dist[name] = cap + 1
            else:
                d = edit_distance_infix(oriented, ref, k=cap)
                dist[name] = cap + 1 if d < 0 else d
        ranked = sorted(dist.values())
        gap = ranked[1] - ranked[0] if len(ranked) > 1 else seq_len
        winner = min(dist, key=lambda k: (dist[k], k))
        cand = Assignment(winner if gap >= margin else None, gap, dist, oriented)
        if best is None or ranked[0] < best_min:
            best = cand
            best_min = ranked[0]
    assert best is not None
    if best_min > max_error_rate * seq_len:
        return Assignment(OFF_TARGET, best.margin, best.distances, best.oriented)
    return best


def assign_reads(
    reads: list[ReadRecord],
    refs: dict[str, str],
    settings: HybridSettings,
    names: dict[str, list[str]] | None = None,
    *,
    threads: int = 1,
) -> dict[str, list[str]]:
    """Map allele -> oriented read sequences, plus ``undecided`` and ``off_target``.

    Reads shorter than ``settings.min_fragment_bp`` are not considered. When ``names``
    is given, the read names are appended to it under the same keys (same order).
    Identical sequences are aligned once, and unique sequences are assigned in parallel
    when ``threads > 1``, preserving exact input order.
    """
    out: dict[str, list[str]] = {name: [] for name in refs}
    out[UNDECIDED] = []
    out[OFF_TARGET] = []
    eligible = [
        (rec.name, rec.seq.upper()) for rec in reads if len(rec.seq) >= settings.min_fragment_bp
    ]
    if not eligible:
        return out
    unique = list(dict.fromkeys(seq for _name, seq in eligible))
    worker = partial(
        assign_read,
        refs=refs,
        margin=settings.assign_margin,
        max_error_rate=settings.assign_max_error_rate,
    )
    if threads > 1 and len(unique) >= _ASSIGN_PARALLEL_MIN_READS:
        chunk = max(1, min(16, len(unique) // (threads * 2) or 1))
        with ThreadPoolExecutor(max_workers=threads) as pool:
            results = list(pool.map(worker, unique, chunksize=chunk))
    else:
        results = [worker(seq) for seq in unique]
    assigned = dict(zip(unique, results, strict=True))
    for name, seq in eligible:
        got = assigned[seq]
        key = got.allele or UNDECIDED
        out[key].append(got.oriented)
        if names is not None:
            names.setdefault(key, []).append(name)
    return out


def trim_to_draft(oriented: str, ref: str, flank_bp: int, draft_len: int) -> str:
    """Cut an assigned read to the part aligned inside the draft (drop ladder flanks).

    ``flank_bp`` must be the actual left-flank length prepended to the draft in ``ref``
    (see :func:`actual_left_flank_bp`).
    """
    if flank_bp < 0 or draft_len < 0 or flank_bp + draft_len > len(ref):
        raise ValueError(
            f"invalid draft slice [{flank_bp}, {flank_bp + draft_len}) for reference length {len(ref)}"
        )
    proj = project(oriented, ref, partial=True)
    lo, hi = max(proj.first, flank_bp), min(proj.last, flank_bp + draft_len)
    if hi - lo <= 0:
        return ""
    return oriented[proj.t2q[lo] : proj.t2q[hi]]


def trim_reads_to_draft(
    reads: Sequence[str],
    ref: str,
    flank_bp: int,
    draft_len: int,
    *,
    threads: int = 1,
) -> list[str]:
    """Batch-trim assigned reads to the draft interval, preserving exact input order."""
    if not reads:
        return []
    unique = list(dict.fromkeys(reads))
    worker = partial(trim_to_draft, ref=ref, flank_bp=flank_bp, draft_len=draft_len)
    if threads > 1 and len(unique) >= _TRIM_PARALLEL_MIN_READS:
        chunk = max(1, min(16, len(unique) // (threads * 2) or 1))
        with ThreadPoolExecutor(max_workers=threads) as pool:
            results = list(pool.map(worker, unique, chunksize=chunk))
    else:
        results = [worker(seq) for seq in unique]
    trimmed = dict(zip(unique, results, strict=True))
    return [trimmed[seq] for seq in reads]
