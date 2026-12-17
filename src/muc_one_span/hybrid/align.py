"""edlib-based alignment primitives shared by the hybrid engine stages.

edlib is a core dependency since v0.17.0 (the hybrid engine is the default), so it is
imported at module load; a missing edlib is a broken installation, not an optional extra.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Iterator, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import repeat
from typing import Any, TypeVar

import edlib

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_CIGAR_RE = re.compile(r"(\d+)(\D)")
_PARALLEL_MIN_READS = 32
_PROJ_CHUNK_SIZE = 64
_T = TypeVar("_T")
_U = TypeVar("_U")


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
    diffs: tuple[int, ...] | None = None

    def covers(self, start: int, end: int) -> bool:
        """True when the read covers [start - 1, end] (one anchoring column each side)."""
        return self.first <= max(start - 1, 0) and min(end + 1, len(self.cols)) <= self.last


def project(read: str, cons: str, *, partial: bool = False) -> Columns:
    """Project read onto consensus columns (global, or infix for partial reads)."""
    n = len(cons)
    if not cons:
        return Columns([], {0: read} if read else {}, [0], 0, 0, None if partial else ())
    if not read:
        if partial:
            return Columns([None] * n, {}, [-1] * (n + 1), 0, 0)
        return Columns(["-"] * n, {}, [0] * (n + 1), 0, n, tuple(range(n)))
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
    diffs: list[int] = []
    ti, qi = first, 0
    for n_str, op in _CIGAR_RE.findall(cigar):
        length = int(n_str)
        if op == "=" or op == "X":
            cols[ti : ti + length] = read[qi : qi + length]
            t2q[ti : ti + length] = range(qi, qi + length)
            if op == "X" and not partial:
                diffs.extend(range(ti, ti + length))
            ti += length
            qi += length
        elif op == "I":
            chunk = read[qi : qi + length]
            ins[ti] = ins[ti] + chunk if ti in ins else chunk
            qi += length
        else:
            cols[ti : ti + length] = ["-"] * length
            t2q[ti : ti + length] = [qi] * length
            if not partial:
                diffs.extend(range(ti, ti + length))
            ti += length
    t2q[ti] = qi
    return Columns(cols, ins, t2q, first, ti, None if partial else tuple(diffs))


def global_columns(read: str, cons: str) -> Columns:
    """Globally align a spanning read to cons and project onto consensus columns."""
    return project(read, cons)


def iter_projected_map(
    cons: str,
    reads: Sequence[str],
    worker: Callable[[str, str], _T],
    threads: int,
    chunk_size: int = _PROJ_CHUNK_SIZE,
    *,
    copy_result: Callable[[_T], _T] | None = None,
) -> Iterator[tuple[str, _T]]:
    """Run ``worker(read, cons)`` in bounded-memory chunks reusing one ThreadPoolExecutor."""
    n = len(reads)
    if n == 0:
        return
    if threads > 1 and n >= _PARALLEL_MIN_READS:
        with ThreadPoolExecutor(max_workers=threads) as pool:
            for start in range(0, n, chunk_size):
                chunk = reads[start : start + chunk_size]
                unique = list(dict.fromkeys(chunk))
                sub_chunk = max(1, min(16, len(unique) // (threads * 2) or 1))
                cols = pool.map(worker, unique, repeat(cons), chunksize=sub_chunk)
                res_map = dict(zip(unique, cols, strict=True))
                seen: set[str] = set()
                for read in chunk:
                    val = res_map[read]
                    if copy_result is not None and read in seen:
                        yield read, copy_result(val)
                    else:
                        seen.add(read)
                        yield read, val
    else:
        for start in range(0, n, chunk_size):
            chunk = reads[start : start + chunk_size]
            res_map = {r: worker(r, cons) for r in dict.fromkeys(chunk)}
            seen = set()
            for read in chunk:
                val = res_map[read]
                if copy_result is not None and read in seen:
                    yield read, copy_result(val)
                else:
                    seen.add(read)
                    yield read, val


def iter_projected_reads(
    cons: str,
    seqs: Sequence[str],
    precomputed: Mapping[str, Columns],
    threads: int,
    *,
    align_fn: Callable[[str, str], Columns] = global_columns,
) -> Iterator[tuple[int, Columns]]:
    """Yield ``(index, Columns)`` in order, reusing ``precomputed`` in bounded-RAM chunks."""
    if not seqs:
        return
    n = len(seqs)
    missing_est = sum(1 for s in seqs if s not in precomputed) if precomputed else n
    if threads > 1 and missing_est >= _PARALLEL_MIN_READS:
        with ThreadPoolExecutor(max_workers=threads) as pool:
            for start in range(0, n, _PROJ_CHUNK_SIZE):
                chunk = seqs[start : start + _PROJ_CHUNK_SIZE]
                missing = [s for s in dict.fromkeys(chunk) if s not in precomputed]
                if missing:
                    sub_chunk = max(1, min(16, len(missing) // (threads * 2) or 1))
                    cols = pool.map(align_fn, missing, repeat(cons), chunksize=sub_chunk)
                    local = dict(zip(missing, cols, strict=True))
                else:
                    local = {}
                for offset, s in enumerate(chunk):
                    yield start + offset, precomputed[s] if s in precomputed else local[s]
    else:
        for start in range(0, n, _PROJ_CHUNK_SIZE):
            chunk = seqs[start : start + _PROJ_CHUNK_SIZE]
            local = {s: align_fn(s, cons) for s in dict.fromkeys(chunk) if s not in precomputed}
            for offset, s in enumerate(chunk):
                yield start + offset, precomputed[s] if s in precomputed else local[s]


def map_concurrent(fn: Callable[[_T], _U], items: Sequence[_T], threads: int) -> list[_U]:
    """Run ``fn`` across ``items`` concurrently when ``threads >= 2`` and ``len(items) >= 2``."""
    if threads < 2 or len(items) < 2:
        return [fn(item) for item in items]
    with ThreadPoolExecutor(max_workers=min(threads, len(items))) as pool:
        return list(pool.map(fn, items))


Site = tuple[str, int]
RunFast = tuple[Site, int, int, str, str | None, str | None]
SiteSpecs = tuple[
    list[tuple[int, Site]],
    dict[int, Site],
    dict[Site, Any],
    dict[int, tuple[Site, str | None, str | None]],
    dict[int, Site],
    list[tuple[Site, int, int, str]],
    list[RunFast],
]


def boundary_insert(inserted: str, left: str | None, right: str | None) -> str:
    """An insertion slot's allele next to a run: the bases that do not lengthen it."""
    if left:
        inserted = inserted.lstrip(left)
    if right:
        inserted = inserted.rstrip(right)
    return inserted


def build_site_specs(
    cons: str, runs: list[tuple[int, int, str]], wanted: set[Site] | None = None
) -> SiteSpecs:
    """Precompute consensus column, insertion, and homopolymer-run lookup tables."""
    in_run = {i for s, e, _ in runs for i in range(s, e)}
    before = {s: b for s, _e, b in runs}
    after = {e: b for _s, e, b in runs}
    n = len(cons)
    cols = range(n) if wanted is None else sorted(p for k, p in wanted if k == "col" and 0 <= p < n)
    ins_pos = (
        range(n) if wanted is None else sorted(p for k, p in wanted if k == "ins" and 0 <= p < n)
    )
    col_specs = [(pos, ("col", pos)) for pos in cols if pos not in in_run]
    col_map = dict(col_specs)
    full_template: dict[Site, Any] = {key: cons[pos] for pos, key in col_specs}
    boundary_map: dict[int, tuple[Site, str | None, str | None]] = {}
    plain_map: dict[int, Site] = {}
    for pos in ins_pos:
        key = ("ins", pos)
        if pos in before or pos in after:
            boundary_map[pos] = (key, after.get(pos), before.get(pos))
            full_template[key] = ""
        elif pos not in in_run:
            plain_map[pos] = key
            full_template[key] = ""
    run_specs = [
        (("run", s), s, e, b) for s, e, b in runs if wanted is None or ("run", s) in wanted
    ]
    run_fast: list[RunFast] = [
        (key, s, e, b, cons[s - 1] if s > 0 else None, cons[e] if e < n else None)
        for key, s, e, b in run_specs
    ]
    return col_specs, col_map, full_template, boundary_map, plain_map, run_specs, run_fast


def extract_cols_ins(
    cons: str, proj: Columns, specs: SiteSpecs, *, want_diffs: bool = False
) -> tuple[dict[Site, Any], list[tuple[Site, Any]]]:
    """Populate column and insertion sites from ``proj`` using sparse ``Columns.diffs``."""
    col_specs, col_map, full_template, boundary_map, plain_map, _rs, _rf = specs
    pcols, pins = proj.cols, proj.ins
    f: dict[Site, Any] = full_template.copy()
    diffs: list[tuple[Site, Any]] = []
    if proj.diffs is not None:
        for pos in proj.diffs:
            if (key := col_map.get(pos)) is not None:
                val = pcols[pos]
                f[key] = val
                if want_diffs:
                    diffs.append((key, val))
    else:
        for pos, key in col_specs:
            val = pcols[pos]
            f[key] = val
            if want_diffs and val != cons[pos]:
                diffs.append((key, val))
    for pos, ins_seq in pins.items():
        if pos in plain_map:
            key = plain_map[pos]
            f[key] = ins_seq
            if want_diffs and ins_seq:
                diffs.append((key, ins_seq))
        elif pos in boundary_map:
            key, left_b, right_b = boundary_map[pos]
            bval = boundary_insert(ins_seq, left_b, right_b)
            f[key] = bval
            if want_diffs and bval:
                diffs.append((key, bval))
    return f, diffs


def tally_pairs(raw: dict[Site, dict[Any, int]], items: Any) -> None:
    """Accumulate ``(site, allele)`` pairs into nested count dicts."""
    for site, allele in items:
        d = raw.get(site)
        if d is None:
            raw[site] = {allele: 1}
        else:
            d[allele] = d.get(allele, 0) + 1


def read_run_length_span(read: str, qs: int, qe: int, base: str) -> int:
    """Longest stretch of ``base`` in ``read`` around query interval ``[qs, qe)``."""
    a = qs
    while a > 0 and read[a - 1] == base:
        a -= 1
    b = qe if qe > qs else qs
    n_read = len(read)
    while b < n_read and read[b] == base:
        b += 1
    seg = read[a:b]
    if seg.strip(base) == "":
        return len(seg)
    best = run = 0
    for ch in seg:
        if ch == base:
            run += 1
            if run > best:
                best = run
        else:
            run = 0
    return best


def cigar_run_obs(
    read: str,
    cons: str,
    run_fast: Sequence[tuple[Any, int, int, str, str | None, str | None]],
    *,
    want_impure: bool = True,
) -> tuple[dict[Any, int], dict[Any, int]]:
    """Extract clean/impure run observations straight from edlib CIGAR without Columns."""
    if not run_fast or not cons:
        return {}, {}
    if not read:
        proj = global_columns(read, cons)
        c_row: dict[Any, int] = {}
        i_row: dict[Any, int] = {}
        for key, s, e, b, lb, rb in run_fast:
            if (lb is None or proj.cols[s - 1] == lb) and (rb is None or proj.cols[e] == rb):
                left = proj.t2q[s - 1] + 1 if s > 0 else proj.t2q[s]
                right = proj.t2q[e]
                obs = right - left if right > left else 0
                if obs == 0:
                    c_row[key] = 0
                elif want_impure:
                    i_row[key] = read_run_length_span(read, proj.t2q[s], right, b)
        return c_row, i_row
    res = edlib.align(read, cons, mode="NW", task="path")
    cigar = res.get("cigar")
    if not cigar:
        return {}, {}
    n_runs = len(run_fast)
    c_row = {}
    i_row = {}
    r_idx = 0
    ti = qi = 0
    # active entry: [spec_tuple, clean_ok, qs, obs_delta]
    active: list[list[Any]] = []

    for n_str, op in _CIGAR_RE.findall(cigar):
        length = int(n_str)
        if op == "I":
            if active:
                for entry in active:
                    if not entry[1]:
                        continue
                    _k, s, e, b, lb, _rb = entry[0]
                    if (s if lb is not None else 0) <= ti <= e:
                        if (
                            read[qi] == b
                            if length == 1
                            else read.count(b, qi, qi + length) == length
                        ):
                            entry[3] += length
                        else:
                            entry[1] = False
            qi += length
            continue
        ti_end = ti + length
        is_eq = op == "="
        if not active and is_eq:
            while r_idx < n_runs:
                key, s, e, _b, lb, rb = run_fast[r_idx]
                if rb is None:
                    break
                need_lo = s - 1 if lb is not None else s
                if ti <= need_lo and e < ti_end:
                    c_row[key] = e - s
                    r_idx += 1
                else:
                    break
        while r_idx < n_runs:
            spec = run_fast[r_idx]
            s, lb = spec[1], spec[4]
            need_lo = s - 1 if lb is not None else s
            if need_lo >= ti_end:
                break
            if lb is not None and not is_eq and ti <= s - 1 < ti_end:
                r_idx += 1
                continue
            active.append([spec, True, -1, 0])
            r_idx += 1
        if active:
            new_active: list[list[Any]] = []
            for entry in active:
                key, s, e, b, lb, rb = entry[0]
                if lb is not None and not is_eq and ti <= s - 1 < ti_end:
                    continue
                clean_ok = entry[1]
                qs = entry[2]
                obs_delta = entry[3]
                if want_impure and qs == -1 and ti <= s < ti_end:
                    qs = (qi + (s - ti)) if op != "D" else qi
                    entry[2] = qs
                if clean_ok:
                    ov_lo = s if s > ti else ti
                    ov_hi = e if e < ti_end else ti_end
                    if ov_hi > ov_lo:
                        if op == "X":
                            clean_ok = False
                            entry[1] = False
                        elif op == "D":
                            obs_delta -= ov_hi - ov_lo
                            entry[3] = obs_delta
                if rb is not None and ti <= e < ti_end:
                    if is_eq:
                        if clean_ok:
                            c_row[key] = (e - s) + obs_delta
                        elif want_impure:
                            i_row[key] = read_run_length_span(read, qs, qi + (e - ti), b)
                    continue
                if not clean_ok and not want_impure:
                    continue
                new_active.append(entry)
            active = new_active
        ti = ti_end
        if op != "D":
            qi += length
    for spec, clean_ok, qs, obs_delta in active:
        key, s, e, b, _lb, rb = spec
        if rb is None:
            if clean_ok:
                c_row[key] = (e - s) + obs_delta
            elif want_impure:
                i_row[key] = read_run_length_span(read, qs, qi, b)
    return c_row, i_row


def collect_run_support_slices(
    cons: str,
    reads: Sequence[tuple[str, str]],
    target_runs: Sequence[tuple[Any, int, int, str, str | None, str | None]],
    target_peers: set[tuple[int, int]],
    hp_se: Mapping[int, tuple[int, int]],
    comp_items: Sequence[tuple[int, int, int]],
    pre: Mapping[str, Columns],
    cap: int,
    threads: int,
    *,
    use_cigar: bool,
    with_hp_comp: bool,
    align_fn: Callable[[str, str], Columns],
    extract_fn: Callable[..., tuple[dict[Any, int], dict[Any, int]]],
) -> list[
    tuple[
        dict[int, list[tuple[str, int]]],
        dict[tuple[int, int], dict[str, dict[int, int]]],
        dict[int, list[tuple[str, str]]],
    ]
]:
    """Extract hp observations, peer run counts, and competition pieces across read slices."""

    def _run_slice(
        slice_reads: Sequence[tuple[str, str]],
    ) -> tuple[
        dict[int, list[tuple[str, int]]],
        dict[tuple[int, int], dict[str, dict[int, int]]],
        dict[int, list[tuple[str, str]]],
    ]:
        s_hp: dict[int, list[tuple[str, int]]] = {idx: [] for idx in hp_se} if with_hp_comp else {}
        s_peer: dict[tuple[int, int], dict[str, dict[int, int]]] = {}
        s_comp: dict[int, list[tuple[str, str]]] = (
            {idx: [] for idx, _lo, _hi in comp_items} if with_hp_comp else {}
        )
        cache: dict[str, tuple[dict[tuple[int, int], int], list[tuple[int, str]]]] = {}
        for seq, strand in slice_reads:
            cached = cache.get(seq)
            if cached is None:
                if use_cigar and seq not in pre:
                    c_obs, _ = cigar_run_obs(seq, cons, target_runs, want_impure=False)
                    c_hits: list[tuple[int, str]] = []
                else:
                    proj = pre[seq] if seq in pre else align_fn(seq, cons)
                    c_obs, _ = (
                        extract_fn(seq, proj, target_runs, None, True, False)
                        if target_runs
                        else ({}, {})
                    )
                    c_hits = (
                        [(idx, seq[proj.t2q[lo] : proj.t2q[hi]]) for idx, lo, hi in comp_items]
                        if with_hp_comp
                        else []
                    )
                if len(cache) >= _PROJ_CHUNK_SIZE:
                    cache.clear()
                cache[seq] = (c_obs, c_hits)
            else:
                c_obs, c_hits = cached
            if with_hp_comp:
                for idx, se in hp_se.items():
                    if (obs := c_obs.get(se)) is not None:
                        s_hp[idx].append((strand, obs))
                for idx, piece in c_hits:
                    s_comp[idx].append((piece, strand))
            for se, obs in c_obs.items():
                if se in target_peers:
                    obs_c = obs if obs < cap else cap
                    sm = s_peer.get(se)
                    if sm is None:
                        s_peer[se] = {strand: {obs_c: 1}}
                    elif (d := sm.get(strand)) is None:
                        sm[strand] = {obs_c: 1}
                    else:
                        d[obs_c] = d.get(obs_c, 0) + 1
        return s_hp, s_peer, s_comp

    n_reads_total = len(reads)
    missing_est = sum(1 for seq, _ in reads if seq not in pre) if pre else n_reads_total
    if threads > 1 and missing_est >= _PARALLEL_MIN_READS:
        slice_len = max(_PROJ_CHUNK_SIZE, (n_reads_total + threads * 4 - 1) // (threads * 4))
        slices = [reads[i : i + slice_len] for i in range(0, n_reads_total, slice_len)]
        with ThreadPoolExecutor(max_workers=threads) as pool:
            return list(pool.map(_run_slice, slices))
    return [_run_slice(reads)]
