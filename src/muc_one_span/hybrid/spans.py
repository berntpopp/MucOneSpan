"""S1: locate motif-1/motif-9 anchors, orient reads, and categorise them."""

from __future__ import annotations

import hashlib
import heapq
import math
from collections.abc import Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import islice
from typing import Any, Generic, TypeVar

from muc_one_span.config import RepeatDictionary
from muc_one_span.hybrid.align import edit_distance_infix, infix_hit, rc
from muc_one_span.settings import HybridSettings, ReferenceLayoutSettings

PHRED_OFFSET = 33  # FASTQ Phred+33 quality encoding (format definition, not a tunable)
_STREAM_BATCH_SIZE = 2048
_PER_BIN_PROTECTED_CAP = 200
_OTHER_CATEGORY_CAP = 2000
_VALID_ASSAYS = ("amplicon", "genomic")
_T = TypeVar("_T")


@dataclass(frozen=True)
class ReadRecord:
    """One input read as stored in FASTQ."""

    name: str
    seq: str
    qual: str
    is_duplex: bool = False
    mean_qs: float | None = None


@dataclass(frozen=True)
class SpanRead:
    """A spanning read trimmed to motif 1..motif 9 and oriented to the VNTR forward strand."""

    name: str
    seq: str
    mean_q: float
    strand: str  # "+" read was already forward, "-" read was reverse-complemented
    anchor_edits: int
    anchor_basis: str  # "motif" or "flank"
    left_flank: str = ""
    right_flank: str = ""
    left_flank_qual: str = ""
    right_flank_qual: str = ""
    is_duplex: bool = False
    primer_guard_bp: int = 25
    raw_left_flank_len: int = 0

    @property
    def length(self) -> int:
        return len(self.seq)


@dataclass(frozen=True)
class Anchors:
    """Motif 1/9 anchors plus flank anchors used when a motif carries a mutation.

    ``unit_bp`` is the repeat-unit length taken from the loaded dictionary
    (``rd.repeat_length_bp``, 60 bp for the bundled MUC1 dictionary); it is the
    single source of the "unit" used to scale spans and length-model windows.
    """

    left: str
    right: str
    left_flank: str
    right_flank: str
    unit_bp: int

    @classmethod
    def from_dictionary(
        cls, rd: RepeatDictionary, settings: HybridSettings, layout: ReferenceLayoutSettings
    ) -> Anchors:
        """Anchor on the layout's outer fixed repeats (``left_anchor_id``/``right_anchor_id``)."""
        return cls(
            rd.repeats[layout.left_anchor_id],
            rd.repeats[layout.right_anchor_id],
            rd.flanking_left[-settings.flank_anchor_bp :],
            rd.flanking_right[: settings.flank_anchor_bp],
            rd.repeat_length_bp,
        )


@dataclass
class ReadCategories:
    """Reads grouped by anchor evidence (bounded in memory with exact raw totals)."""

    spanning: list[SpanRead] = field(default_factory=list)
    left_anchored: list[ReadRecord] = field(default_factory=list)
    right_anchored: list[ReadRecord] = field(default_factory=list)
    internal_or_offtarget: list[ReadRecord] = field(default_factory=list)
    raw_spanning_total: int | None = None
    raw_bin_counts: dict[int, int] = field(default_factory=dict)
    reservoir_downsampled: bool = False
    raw_left_anchored_total: int | None = None
    raw_right_anchored_total: int | None = None
    raw_internal_total: int | None = None

    def counts(self) -> dict[str, int]:
        return {
            "spanning": (
                self.raw_spanning_total
                if self.raw_spanning_total is not None
                else len(self.spanning)
            ),
            "left_anchored": (
                self.raw_left_anchored_total
                if self.raw_left_anchored_total is not None
                else len(self.left_anchored)
            ),
            "right_anchored": (
                self.raw_right_anchored_total
                if self.raw_right_anchored_total is not None
                else len(self.right_anchored)
            ),
            "internal_or_offtarget": (
                self.raw_internal_total
                if self.raw_internal_total is not None
                else len(self.internal_or_offtarget)
            ),
        }


def _mean_q(qual: str) -> float:
    return sum(qual.encode("latin1")) / len(qual) - PHRED_OFFSET if qual else 0.0


def _has_motif(target: str, motif: str, k: int) -> bool:
    if motif and motif in target:
        return True
    return infix_hit(motif, target, k) is not None


@lru_cache(maxsize=32)
def _anchor_rc_info(left: str, right: str) -> tuple[str, str, int]:
    """Return ``(rc(left), rc(right), min_rc_infix_distance)`` cached per anchor pair."""
    if not left or not right:
        return "", "", 0
    rc_left, rc_right = rc(left), rc(right)
    min_dist = min(
        edit_distance_infix(left, rc_left),
        edit_distance_infix(left, rc_right),
        edit_distance_infix(right, rc_left),
        edit_distance_infix(right, rc_right),
    )
    return rc_left, rc_right, min_dist


def _motif_span_in(
    target: str, anchors: Anchors, k: int
) -> tuple[tuple[int, int, int, str] | None, bool, bool]:
    """Return (motif_span_hit, has_left_motif, has_right_motif_after_left) without flanks."""
    pos_l = target.find(anchors.left) if anchors.left else -1
    if pos_l != -1:
        left: tuple[int, int, int] | None = (pos_l, pos_l + len(anchors.left), 0)
    else:
        left = infix_hit(anchors.left, target, k)
    if left is None:
        return None, False, False
    pos_r = target.find(anchors.right, left[1]) if anchors.right else -1
    if pos_r != -1:
        right: tuple[int, int, int] | None = (pos_r, pos_r + len(anchors.right), 0)
    else:
        tail = infix_hit(anchors.right, target[left[1] :], k)
        right = None if tail is None else (tail[0] + left[1], tail[1] + left[1], tail[2])
    if right is None:
        return None, True, False
    return (left[0], right[1], left[2] + right[2], "motif"), True, True


def _flank_span_in(target: str, anchors: Anchors, kf: int) -> tuple[int, int, int, str] | None:
    """Return (start, end_excl, edits, 'flank') via flank anchors, or None."""
    pos_lf = target.find(anchors.left_flank) if anchors.left_flank else -1
    if pos_lf != -1:
        lf: tuple[int, int, int] | None = (pos_lf, pos_lf + len(anchors.left_flank), 0)
    else:
        lf = infix_hit(anchors.left_flank, target, kf)
    if lf is None:
        return None
    pos_rf = target.find(anchors.right_flank, lf[1]) if anchors.right_flank else -1
    if pos_rf != -1:
        rf: tuple[int, int, int] | None = (pos_rf, pos_rf + len(anchors.right_flank), 0)
    else:
        tail = infix_hit(anchors.right_flank, target[lf[1] :], kf)
        rf = None if tail is None else (tail[0] + lf[1], tail[1] + lf[1], tail[2])
    if rf is None:
        return None
    return (lf[1], rf[0], lf[2] + rf[2], "flank")


def _make_span_read(
    rec: ReadRecord,
    hit: tuple[int, int, int, str],
    strand: str,
    target: str,
    qual: str,
    settings: HybridSettings,
    primer_guard: int,
) -> SpanRead:
    start, end, edits, basis = hit
    flank_slice = settings.flank_slice_bp
    l_lo = min(start, primer_guard)
    l_start = max(l_lo, start - flank_slice)
    r_hi = max(end, len(target) - primer_guard)
    r_end = min(r_hi, end + flank_slice)
    return SpanRead(
        rec.name,
        target[start:end],
        _mean_q(qual[start:end]),
        strand,
        edits,
        basis,
        left_flank=target[l_start:start],
        right_flank=target[end:r_end],
        left_flank_qual=qual[l_start:start],
        right_flank_qual=qual[end:r_end],
        is_duplex=rec.is_duplex,
        primer_guard_bp=primer_guard,
        raw_left_flank_len=start,
    )


def _exact_reverse_span(
    seq: str,
    anchors: Anchors,
    rc_left: str,
    rc_right: str,
    lo: int,
    hi: int,
) -> tuple[int, int, int, str] | None:
    """Return exact 0-edit ``-`` motif span in ``rc(seq)`` coordinates via rfind, if any."""
    if not rc_left or not rc_right:
        return None
    pos_rc_l = seq.rfind(rc_left)
    if pos_rc_l == -1:
        return None
    pos_rc_r = seq.rfind(rc_right, 0, pos_rc_l)
    if pos_rc_r == -1:
        return None
    span_len = (pos_rc_l + len(rc_left)) - pos_rc_r
    if not (lo <= span_len <= hi):
        return None
    if (
        anchors.left_flank
        and anchors.right_flank
        and anchors.left_flank in seq
        and anchors.right_flank in seq
    ):
        return None
    n = len(seq)
    return (n - (pos_rc_l + len(rc_left)), n - pos_rc_r, 0, "motif")


def _categorize_one(
    rec: ReadRecord,
    anchors: Anchors,
    settings: HybridSettings,
    lo: int,
    hi: int,
    primer_guard: int,
    rc_far: bool,
    rc_left: str,
    rc_right: str,
) -> tuple[str, SpanRead | ReadRecord]:
    k = settings.anchor_max_edits
    seq = rec.seq.upper()
    if len(seq) < lo:
        rev = rc(seq)
        has_left = _has_motif(seq, anchors.left, k) or _has_motif(rev, anchors.left, k)
        has_right = _has_motif(seq, anchors.right, k) or _has_motif(rev, anchors.right, k)
        if has_left and not has_right:
            return "left_anchored", rec
        if has_right and not has_left:
            return "right_anchored", rec
        return "internal_or_offtarget", rec

    pos_l = seq.find(anchors.left) if anchors.left else -1
    pos_r = (
        seq.find(anchors.right, pos_l + len(anchors.left)) if pos_l != -1 and anchors.right else -1
    )
    if pos_l != -1 and pos_r != -1:
        fwd_end = pos_r + len(anchors.right)
        if lo <= fwd_end - pos_l <= hi:
            return "spanning", _make_span_read(
                rec, (pos_l, fwd_end, 0, "motif"), "+", seq, rec.qual, settings, primer_guard
            )
    elif rc_far:
        exact_rev = _exact_reverse_span(seq, anchors, rc_left, rc_right, lo, hi)
        if exact_rev is not None:
            return "spanning", _make_span_read(
                rec, exact_rev, "-", rc(seq), rec.qual[::-1], settings, primer_guard
            )

    fwd_hit, fwd_left, fwd_right = _motif_span_in(seq, anchors, k)
    best: tuple[tuple[int, int, int, str], str, str, str] | None = None
    if fwd_hit is not None:
        best = (fwd_hit, "+", seq, rec.qual)
        f_start, f_end, f_edits, _ = fwd_hit
        if lo <= f_end - f_start <= hi and (f_edits == 0 or rc_far):
            return "spanning", _make_span_read(
                rec, fwd_hit, "+", seq, rec.qual, settings, primer_guard
            )

    rev = rc(seq)
    rev_hit, rev_left, rev_right = _motif_span_in(rev, anchors, k)
    if rev_hit is not None and (best is None or rev_hit[2] < best[0][2]):
        best = (rev_hit, "-", rev, rec.qual[::-1])
    if best is not None:
        (start, end, _, _), strand, target, qual = best
        if lo <= end - start <= hi:
            return "spanning", _make_span_read(
                rec, best[0], strand, target, qual, settings, primer_guard
            )

    kf = max(settings.flank_anchor_edit_floor, k // settings.flank_anchor_edit_divisor)
    if fwd_hit is None:
        flank_f = _flank_span_in(seq, anchors, kf)
        if flank_f is not None and (best is None or flank_f[2] < best[0][2]):
            best = (flank_f, "+", seq, rec.qual)
    if rev_hit is None:
        flank_r = _flank_span_in(rev, anchors, kf)
        if flank_r is not None and (best is None or flank_r[2] < best[0][2]):
            best = (flank_r, "-", rev, rec.qual[::-1])
    if best is not None:
        (start, end, _, _), strand, target, qual = best
        if lo <= end - start <= hi:
            return "spanning", _make_span_read(
                rec, best[0], strand, target, qual, settings, primer_guard
            )

    has_left = fwd_left or rev_left
    has_right = fwd_right or rev_right
    if not has_right:
        has_right = _has_motif(seq, anchors.right, k) or _has_motif(rev, anchors.right, k)
    if has_left and not has_right:
        return "left_anchored", rec
    if has_right and not has_left:
        return "right_anchored", rec
    return "internal_or_offtarget", rec


class _MaxEntry(Generic[_T]):
    """Max-heap entry ordered by inverted ``(h, tie)`` so heap[0] holds the largest key."""

    __slots__ = ("h", "item", "tie")

    def __init__(self, h: int, tie: tuple[Any, ...], item: _T) -> None:
        self.h = h
        self.tie = tie
        self.item = item

    def __lt__(self, other: _MaxEntry[_T]) -> bool:
        if self.h != other.h:
            return self.h > other.h
        return self.tie > other.tie


class _BottomK(Generic[_T]):
    """Order-invariant bounded streaming bottom-k reservoir."""

    __slots__ = ("_cap", "_heap")

    def __init__(self, capacity: int) -> None:
        self._cap = capacity
        self._heap: list[_MaxEntry[_T]] = []

    def add(self, h: int, tie: tuple[Any, ...], item: _T) -> None:
        if self._cap <= 0:
            return
        if len(self._heap) < self._cap:
            heapq.heappush(self._heap, _MaxEntry(h, tie, item))
            return
        top = self._heap[0]
        if h < top.h or (h == top.h and tie < top.tie):
            heapq.heapreplace(self._heap, _MaxEntry(h, tie, item))

    def items(self) -> list[_T]:
        return [entry.item for entry in self._heap]

    def entries(self) -> list[_MaxEntry[_T]]:
        return list(self._heap)


def _hash64(seed: int, *parts: str) -> int:
    payload = f"{seed}\0" + "\0".join(parts)
    return int.from_bytes(hashlib.blake2b(payload.encode(), digest_size=8).digest(), "big")


def _span_tie(sp: SpanRead) -> tuple[Any, ...]:
    return (
        sp.name,
        sp.seq,
        sp.strand,
        sp.left_flank,
        sp.right_flank,
        sp.mean_q,
        sp.anchor_edits,
        sp.anchor_basis,
        sp.is_duplex,
        sp.raw_left_flank_len,
    )


def _record_tie(rec: ReadRecord) -> tuple[Any, ...]:
    return (
        rec.name,
        rec.seq,
        rec.qual,
        rec.is_duplex,
        -1.0 if rec.mean_qs is None else rec.mean_qs,
    )


def _allocate_bins(
    raw_bin_counts: dict[int, int],
    pools: dict[int, list[_MaxEntry[SpanRead]]],
    cap: int,
) -> dict[int, int]:
    """Deterministic Hamilton largest-remainder proportional allocation capped by availability."""
    alloc = dict.fromkeys(pools, 0)
    remaining = min(cap, sum(len(pool) for pool in pools.values()))
    while remaining > 0:
        active = [b for b in sorted(pools) if alloc[b] < len(pools[b])]
        if not active:
            break
        active_total = sum(raw_bin_counts[b] for b in active)
        exact = {b: remaining * raw_bin_counts[b] / active_total for b in active}
        added = 0
        for b in active:
            take = min(len(pools[b]) - alloc[b], int(exact[b]))
            alloc[b] += take
            added += take
        remaining -= added
        if remaining == 0:
            break
        if added == 0:
            still_active = [b for b in active if alloc[b] < len(pools[b])]
            still_active.sort(key=lambda b: (-(exact[b] - int(exact[b])), -raw_bin_counts[b], b))
            give = min(remaining, len(still_active))
            for b in still_active[:give]:
                alloc[b] += 1
            remaining -= give
    return alloc


class _SpanReservoir:
    """Binned order-invariant streaming reservoir for spanning reads."""

    def __init__(self, cap: int, unit_bp: int, seed: int) -> None:
        self.cap = cap
        self.unit_bp = unit_bp
        self.seed = seed
        self.raw_total = 0
        self.bin_counts: dict[int, int] = {}
        self._global: _BottomK[SpanRead] = _BottomK(2 * cap)
        self._per_bin: dict[int, _BottomK[SpanRead]] = {}
        self._per_bin_cap = min(cap, _PER_BIN_PROTECTED_CAP)

    def add(self, sp: SpanRead) -> None:
        self.raw_total += 1
        bin_id = round(sp.length / self.unit_bp)
        self.bin_counts[bin_id] = self.bin_counts.get(bin_id, 0) + 1
        h = _hash64(self.seed, sp.name, sp.seq, sp.strand)
        tie = _span_tie(sp)
        self._global.add(h, tie, sp)
        bucket = self._per_bin.get(bin_id)
        if bucket is None:
            bucket = _BottomK(self._per_bin_cap)
            self._per_bin[bin_id] = bucket
        bucket.add(h, tie, sp)

    def finalize(self) -> tuple[list[SpanRead], bool]:
        if self.raw_total <= self.cap:
            entries = self._global.entries()
            entries.sort(key=lambda e: (e.h, e.tie))
            return [e.item for e in entries], False
        by_bin: dict[int, list[_MaxEntry[SpanRead]]] = {}
        seen_ids: dict[int, set[int]] = {}
        for entry in self._global.entries():
            b = round(entry.item.length / self.unit_bp)
            seen = seen_ids.setdefault(b, set())
            seen.add(id(entry.item))
            by_bin.setdefault(b, []).append(entry)
        for b, bucket in self._per_bin.items():
            seen = seen_ids.setdefault(b, set())
            pool = by_bin.setdefault(b, [])
            for entry in bucket.entries():
                if id(entry.item) not in seen:
                    seen.add(id(entry.item))
                    pool.append(entry)
        for pool in by_bin.values():
            pool.sort(key=lambda e: (e.h, e.tie))
        alloc = _allocate_bins(self.bin_counts, by_bin, self.cap)
        selected = [entry for b in sorted(by_bin) for entry in by_bin[b][: alloc[b]]]
        selected.sort(key=lambda e: (e.h, e.tie))
        return [e.item for e in selected], True


def _iter_batches(reads: Iterable[ReadRecord], size: int) -> Iterator[list[ReadRecord]]:
    it = iter(reads)
    while batch := list(islice(it, size)):
        yield batch


def _classify_slice(
    batch: list[ReadRecord],
    anchors: Anchors,
    settings: HybridSettings,
    lo: int,
    hi: int,
    primer_guard: int,
    rc_far: bool,
    rc_left: str,
    rc_right: str,
) -> list[tuple[str, SpanRead | ReadRecord]]:
    return [
        _categorize_one(rec, anchors, settings, lo, hi, primer_guard, rc_far, rc_left, rc_right)
        for rec in batch
    ]


def categorize_reads(
    reads: Iterable[ReadRecord],
    anchors: Anchors,
    settings: HybridSettings,
    *,
    assay: str = "amplicon",
    threads: int = 1,
) -> ReadCategories:
    """Classify reads as spanning (oriented, trimmed) / one-end anchored / other."""
    if assay not in _VALID_ASSAYS:
        raise ValueError(f"assay must be one of {_VALID_ASSAYS!r}, got {assay!r}")
    if type(threads) is not int or threads < 1:
        raise ValueError(f"threads must be an integer >= 1, got {threads!r}")

    k = settings.anchor_max_edits
    lo = settings.min_span_units * anchors.unit_bp
    hi = settings.max_span_units * anchors.unit_bp
    primer_guard = settings.amplicon_primer_guard_bp if assay == "amplicon" else 0
    rc_left, rc_right, min_rc_dist = _anchor_rc_info(anchors.left, anchors.right)
    rc_far = bool(anchors.left and anchors.right) and (min_rc_dist > 2 * k)

    cap = settings.max_spanning_reads_cap
    cap_other = min(cap, _OTHER_CATEGORY_CAP)
    span_res = _SpanReservoir(cap, anchors.unit_bp, settings.seed)
    left_res: _BottomK[ReadRecord] = _BottomK(cap_other)
    right_res: _BottomK[ReadRecord] = _BottomK(cap_other)
    other_res: _BottomK[ReadRecord] = _BottomK(cap_other)
    raw_left = 0
    raw_right = 0
    raw_other = 0

    def _consume(category: str, obj: SpanRead | ReadRecord) -> None:
        nonlocal raw_left, raw_right, raw_other
        if category == "spanning":
            assert isinstance(obj, SpanRead)
            span_res.add(obj)
            return
        assert isinstance(obj, ReadRecord)
        h = _hash64(settings.seed, obj.name, obj.seq, obj.qual)
        tie = _record_tie(obj)
        if category == "left_anchored":
            raw_left += 1
            left_res.add(h, tie, obj)
        elif category == "right_anchored":
            raw_right += 1
            right_res.add(h, tie, obj)
        else:
            raw_other += 1
            other_res.add(h, tie, obj)

    if threads == 1:
        for rec in reads:
            category, obj = _categorize_one(
                rec, anchors, settings, lo, hi, primer_guard, rc_far, rc_left, rc_right
            )
            _consume(category, obj)
    else:
        with ThreadPoolExecutor(max_workers=threads) as pool:
            for batch in _iter_batches(reads, _STREAM_BATCH_SIZE):
                if len(batch) < 32:
                    for rec in batch:
                        category, obj = _categorize_one(
                            rec, anchors, settings, lo, hi, primer_guard, rc_far, rc_left, rc_right
                        )
                        _consume(category, obj)
                    continue
                sub_size = max(1, math.ceil(len(batch) / threads))
                slices = [batch[i : i + sub_size] for i in range(0, len(batch), sub_size)]
                futures = [
                    pool.submit(
                        _classify_slice,
                        s,
                        anchors,
                        settings,
                        lo,
                        hi,
                        primer_guard,
                        rc_far,
                        rc_left,
                        rc_right,
                    )
                    for s in slices
                ]
                for fut in futures:
                    for category, obj in fut.result():
                        _consume(category, obj)

    spanning, downsampled = span_res.finalize()
    left_items = sorted(left_res.items(), key=lambda r: (r.name, r.seq, r.qual))
    right_items = sorted(right_res.items(), key=lambda r: (r.name, r.seq, r.qual))
    other_items = sorted(other_res.items(), key=lambda r: (r.name, r.seq, r.qual))
    return ReadCategories(
        spanning=spanning,
        left_anchored=left_items,
        right_anchored=right_items,
        internal_or_offtarget=other_items,
        raw_spanning_total=span_res.raw_total,
        raw_bin_counts=dict(sorted(span_res.bin_counts.items())),
        reservoir_downsampled=downsampled,
        raw_left_anchored_total=raw_left,
        raw_right_anchored_total=raw_right,
        raw_internal_total=raw_other,
    )
