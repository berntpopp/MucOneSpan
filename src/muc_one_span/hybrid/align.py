"""edlib-based alignment primitives shared by the hybrid engine stages.

edlib is a core dependency since v0.17.0 (the hybrid engine is the default), so it is
imported at module load; a missing edlib is a broken installation, not an optional extra.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any

import edlib

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_CIGAR_RE = re.compile(r"(\d+)(\D)")


def rc(seq: str) -> str:
    """Reverse complement."""
    return seq.translate(_COMP)[::-1]


def cigar_ops(cigar: str | None) -> list[tuple[int, str]]:
    """Parse an extended CIGAR (=, X, I, D) into (length, op) pairs."""
    if not cigar:
        return []
    return [(int(n), op) for n, op in _CIGAR_RE.findall(cigar)]


def _resolve_location(res: dict[str, Any]) -> tuple[int, int, int] | None:
    """Extract resolved (start, end, edits) from an edlib alignment result, or None.

    edlib can report a non-negative ``editDistance`` with an unresolved (``None``)
    start location, most often when the search window collapses to an empty target
    substring (for example a fragment read whose sequence ends exactly at an anchor).
    That is not a valid hit, so it is rejected here rather than propagated.
    """
    if res["editDistance"] < 0 or not res["locations"]:
        return None
    start, end = res["locations"][0]
    if start is None or end is None:
        return None
    return int(start), int(end), int(res["editDistance"])


def infix_hit(query: str, target: str, k: int) -> tuple[int, int, int] | None:
    """Best infix location of query in target with at most k edits (start, end_excl, edits).

    Retries with ``task="path"`` (a full traceback, which recomputes the location from
    scratch) only when ``task="locations"`` found a hit within ``k`` edits
    (``editDistance >= 0``) but left the start unresolved; if ``editDistance < 0``
    there is no match within ``k`` and no retry is needed.
    """
    res = edlib.align(query, target, mode="HW", task="locations", k=k)
    if res["editDistance"] < 0:
        return None
    hit = _resolve_location(res)
    if hit is None:
        hit = _resolve_location(edlib.align(query, target, mode="HW", task="path", k=k))
    if hit is None:
        return None
    start, end, edits = hit
    return start, end + 1, edits


def edit_distance_infix(query: str, target: str, *, k: int = -1) -> int:
    """Edit distance of query aligned fully inside target (semi-global), optionally banded by k."""
    return int(edlib.align(query, target, mode="HW", task="distance", k=k)["editDistance"])


def edit_distance(a: str, b: str) -> int:
    """Global edit distance."""
    return int(edlib.align(a, b, mode="NW", task="distance")["editDistance"])


@dataclass
class Columns:
    """A read projected onto consensus columns.

    ``cols[i]`` is the read base, ``"-"`` for a deletion, or ``None`` where a partial
    read does not cover column ``i``. ``ins[i]`` holds read bases inserted before
    column ``i`` (``i == len(cons)`` at the end). ``t2q`` maps consensus positions
    (``len(cons) + 1`` entries) to read positions, ``-1`` where uncovered.
    """

    cols: list[str | None]
    ins: dict[int, str]
    t2q: list[int]
    first: int
    last: int  # covered consensus interval [first, last)

    def covers(self, start: int, end: int) -> bool:
        """True when the read covers [start - 1, end] (one anchoring column each side)."""
        return self.first <= max(start - 1, 0) and min(end + 1, len(self.cols)) <= self.last


def project(read: str, cons: str, *, partial: bool = False) -> Columns:
    """Project read onto consensus columns (global, or infix for partial reads)."""
    n = len(cons)
    if not cons:
        return Columns([], {0: read} if read else {}, [0], 0, 0)
    if not read:
        if partial:
            return Columns([None] * n, {}, [-1] * (n + 1), 0, 0)
        return Columns(["-"] * n, {}, [0] * (n + 1), 0, n)
    res = edlib.align(read, cons, mode="HW" if partial else "NW", task="path")
    cigar = res.get("cigar")
    if not cigar:
        return Columns([None] * n, {}, [-1] * (n + 1), 0, 0)
    if partial:
        locs = res.get("locations")
        if not locs or locs[0][0] is None:
            return Columns([None] * n, {}, [-1] * (n + 1), 0, 0)
        first = int(locs[0][0])
    else:
        first = 0
    cols: list[str | None] = [None] * n
    t2q = [-1] * (n + 1)
    ins: dict[int, str] = {}
    ti, qi = first, 0
    for n_str, op in _CIGAR_RE.findall(cigar):
        length = int(n_str)
        if op == "=" or op == "X":
            cols[ti : ti + length] = read[qi : qi + length]
            t2q[ti : ti + length] = range(qi, qi + length)
            ti += length
            qi += length
        elif op == "I":
            chunk = read[qi : qi + length]
            ins[ti] = ins[ti] + chunk if ti in ins else chunk
            qi += length
        else:
            cols[ti : ti + length] = ["-"] * length
            t2q[ti : ti + length] = [qi] * length
            ti += length
    t2q[ti] = qi
    return Columns(cols, ins, t2q, first, ti)


def global_columns(read: str, cons: str) -> Columns:
    """Globally align a spanning read to cons and project onto consensus columns."""
    return project(read, cons)
