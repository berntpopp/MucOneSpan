"""S3/S7: POA draft, majority pileup polishing and homopolymer median vote.

Every tunable here (the POA sampling window, the insertion-vote majority fraction, the
homopolymer minimum run length, the number of rounds and the homopolymer-vote switch) is
a validated ``HybridSettings`` field (``muc_one_span.settings``). The parameters have no
defaults: callers pass the values of the ``RuntimeSettings`` they run with, so a user's
configuration can never be silently replaced by the package defaults.
"""

from __future__ import annotations

import random
import statistics
from collections import Counter
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import Any, TypeVar

from muc_one_span.hybrid.align import Columns, global_columns, project
from muc_one_span.hybrid.poa import PoaBackend
from muc_one_span.hybrid.spans import SpanRead

_PARALLEL_PROJ_MIN = 32
_T = TypeVar("_T")


def sample_reads(items: Sequence[_T], limit: int, rng: random.Random) -> list[_T]:
    """Return at most ``limit`` items, prioritizing ``is_duplex=True`` reads deterministically."""
    if limit <= 0 or not items:
        return []
    duplex = [x for x in items if getattr(x, "is_duplex", False)]
    if not duplex:
        return rng.sample(items, min(limit, len(items)))
    if len(duplex) >= limit:
        return rng.sample(duplex, limit)
    simplex = [x for x in items if not getattr(x, "is_duplex", False)]
    return duplex + rng.sample(simplex, min(limit - len(duplex), len(simplex)))


def draft_consensus(
    members: list[SpanRead],
    n_poa: int,
    rng: random.Random,
    backend: PoaBackend,
    *,
    sample_window_floor_bp: float,
    sample_window_frac: float,
) -> str:
    """POA over a random sample of near-modal members (duplex reads prioritized).

    Members within ``max(sample_window_floor_bp, sample_window_frac * median)`` of the
    median length are "near"; duplex reads (``is_duplex=True``) fill ``n_poa`` before
    simplex reads are sampled (falling back to all members when none are near, which
    cannot happen since the median member always qualifies).
    """
    ordered = sorted(members, key=lambda m: (m.name, m.seq))
    median = statistics.median(m.length for m in ordered)
    tol = max(sample_window_floor_bp, sample_window_frac * median)
    near = [m for m in ordered if abs(m.length - median) <= tol] or ordered
    sample = sample_reads(near, n_poa, rng)
    return backend.consensus([m.seq for m in sample])


def _project_one(item: tuple[str, str, bool]) -> Columns:
    read, cons, is_partial = item
    return project(read, cons, partial=True) if is_partial else global_columns(read, cons)


def _projections(
    cons: str, full: list[str], partial: list[str], *, threads: int = 1
) -> list[tuple[str, Columns, bool]]:
    """Spanning reads align globally; fragments align as infixes and cover only part."""
    u_full = list(dict.fromkeys(full))
    u_part = list(dict.fromkeys(partial))
    tasks = [(r, cons, False) for r in u_full] + [(r, cons, True) for r in u_part]
    if threads > 1 and len(tasks) >= _PARALLEL_PROJ_MIN:
        chunk = max(1, min(16, len(tasks) // (threads * 2) or 1))
        with ThreadPoolExecutor(max_workers=threads) as pool:
            cols = list(pool.map(_project_one, tasks, chunksize=chunk))
    else:
        cols = [_project_one(task) for task in tasks]
    n_full = len(u_full)
    full_map = dict(zip(u_full, cols[:n_full], strict=True))
    part_map = dict(zip(u_part, cols[n_full:], strict=True))
    return [(r, full_map[r], False) for r in full] + [(r, part_map[r], True) for r in partial]


def pileup_polish(
    cons: str,
    full: list[str],
    partial: list[str] | None = None,
    *,
    insertion_majority_frac: float,
    _projections_in: list[tuple[str, Columns, bool]] | None = None,
    threads: int = 1,
) -> tuple[str, int]:
    """One majority-vote round; each column/insertion slot is voted only by covering reads.

    A column takes its plurality base. An insertion slot is only accepted when its
    winning (nonempty) vote exceeds ``insertion_majority_frac`` of the covering votes.
    """
    n = len(cons)
    col: list[dict[str | None, int]] = [{} for _ in range(n)]
    ins: dict[int, Counter[str]] = {}
    projections = (
        _projections_in
        if _projections_in is not None
        else _projections(cons, full, partial or [], threads=threads)
    )
    full_count = 0
    partial_diff = [0] * (n + 2)
    for _read, proj, is_partial in projections:
        pcols = proj.cols
        for pos in range(proj.first, proj.last):
            c = col[pos]
            b = pcols[pos]
            c[b] = c.get(b, 0) + 1
        if is_partial:
            if proj.first + 1 < proj.last:
                partial_diff[proj.first + 1] += 1
                partial_diff[proj.last] -= 1
                for pos, seq in proj.ins.items():
                    if proj.first < pos < proj.last:
                        ic = ins.get(pos)
                        if ic is None:
                            ic = Counter()
                            ins[pos] = ic
                        ic[seq] += 1
        else:
            full_count += 1
            for pos, seq in proj.ins.items():
                ic = ins.get(pos)
                if ic is None:
                    ic = Counter()
                    ins[pos] = ic
                ic[seq] += 1
    out: list[str] = []
    changes = 0
    running_partial = 0
    for pos in range(n + 1):
        running_partial += partial_diff[pos]
        ic = ins.get(pos)
        if ic:
            cov = full_count + running_partial
            ins_vote, ins_count = ic.most_common(1)[0]
            empty_count = cov - sum(ic.values())
            if ins_vote and ins_count > empty_count and ins_count > insertion_majority_frac * cov:
                out.append(ins_vote)
                changes += 1
        if pos < n:
            c = col[pos]
            base = max(c.items(), key=lambda item: item[1])[0] if c else cons[pos]
            if base != "-":
                out.append(str(base))
            changes += int(base != cons[pos])
    return "".join(out), changes


def _runs(seq: str, min_len: int) -> list[tuple[int, int, str]]:
    """Homopolymer runs of at least ``min_len`` as (start, end_excl, base)."""
    runs, i = [], 0
    n = len(seq)
    while i < n:
        ch = seq[i]
        j = i + 1
        while j < n and seq[j] == ch:
            j += 1
        if j - i >= min_len:
            runs.append((i, j, ch))
        i = j
    return runs


def read_run_length(read: str, t2q: list[int], start: int, end: int, base: str) -> int:
    """Longest stretch of ``base`` in the read around the interval mapped to [start, end)."""
    qs, qe = t2q[start], t2q[end]
    a = qs
    while a > 0 and read[a - 1] == base:
        a -= 1
    b = max(qe, qs)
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


def run_observation(read: str, proj: Columns, cons: str, start: int, end: int) -> int | None:
    """Length of the consensus run ``[start, end)`` in the read, or None if unobservable.

    A read observes the run only when it keeps both consensus bases that bound the run
    and every read base between them is the run's base. A read that lost or
    substituted a bounding base (``GCG C5 A`` read as ``GCC C5 A``) merges the run with
    a neighbouring stretch, and a read with another base inside the run (a drafted
    ``G C5 G`` read as ``GCG CCC G``) splits it; neither length is the run's length.
    A run at either end of the consensus has no bounding base on that side.
    """
    pcols = proj.cols
    if start > 0 and pcols[start - 1] != cons[start - 1]:
        return None
    if end < len(cons) and pcols[end] != cons[end]:
        return None
    pt2q = proj.t2q
    left = pt2q[start - 1] + 1 if start > 0 else pt2q[start]
    right = pt2q[end]
    if right <= left:
        return 0
    obs = right - left
    base = cons[start]
    if obs == 1:
        return 1 if read[left] == base else None
    return obs if read.count(base, left, right) == obs else None


def run_bounded(proj: Columns, cons: str, start: int, end: int) -> bool:
    """True when the read keeps both consensus bases that bound the run ``[start, end)``.

    A run at either end of the consensus has no bounding base on that side. A bounded
    read that does not observe the run cleanly (``run_observation``) has another base
    inside it: the look of insG or delinsAT in an X unit's C7 run.
    """
    pcols = proj.cols
    if start > 0 and pcols[start - 1] != cons[start - 1]:
        return False
    return not (end < len(cons) and pcols[end] != cons[end])


def extract_run_obs(
    read: str,
    proj: Columns,
    run_fast: Sequence[tuple[Any, int, int, str, str | None, str | None]],
    f: dict[Any, Any] | None,
    want_clean: bool,
    want_impure: bool,
    diffs_out: list[tuple[Any, Any]] | None = None,
) -> tuple[dict[Any, int], dict[Any, int]]:
    """Extract clean and bounded-impure homopolymer-run lengths in one projection pass."""
    pcols, pt2q = proj.cols, proj.t2q
    c_row: dict[Any, int] = {}
    i_row: dict[Any, int] = {}
    for key, s, e, b, lb, rb in run_fast:
        if (lb is None or pcols[s - 1] == lb) and (rb is None or pcols[e] == rb):
            left = pt2q[s - 1] + 1 if s > 0 else pt2q[s]
            right = pt2q[e]
            obs = right - left if right > left else 0
            if obs == 0 or (read[left] == b if obs == 1 else read.count(b, left, right) == obs):
                if want_clean:
                    c_row[key] = obs
                if f is not None:
                    val = (
                        obs
                        if (lb is not None and rb is not None)
                        else read_run_length(read, pt2q, s, e, b)
                    )
                    f[key] = val
                    if diffs_out is not None:
                        diffs_out.append((key, val))
                continue
            if f is not None or want_impure:
                run_len = read_run_length(read, pt2q, s, e, b)
                if f is not None:
                    f[key] = run_len
                    if diffs_out is not None:
                        diffs_out.append((key, run_len))
                if want_impure:
                    i_row[key] = run_len
        elif f is not None:
            run_len = read_run_length(read, pt2q, s, e, b)
            f[key] = run_len
            if diffs_out is not None:
                diffs_out.append((key, run_len))
    return c_row, i_row


def _median_run_length(lengths: list[int], current: int) -> int:
    """Median run length floored at 1; exact .5 ties preserve/round toward ``current``."""
    if not lengths:
        return current
    ordered = sorted(lengths)
    mid = len(ordered) // 2
    if len(ordered) % 2 == 1:
        return max(1, ordered[mid])
    lo, hi = ordered[mid - 1], ordered[mid]
    half = (lo + hi) // 2
    if (lo + hi) % 2 == 0 or current <= half:
        return max(1, half)
    return max(1, half + 1)


_MIN_STRAND_VOTE_READS = 10
_MIN_STRAND_PEER_OBS = 20
_MIN_STRAND_PURITY_DIFF = 0.10
_STRAND_PEER_LONG_MIN_LEN = 5


def _mode_count(lengths: list[int]) -> int:
    return Counter(lengths).most_common(1)[0][1] if lengths else 0


def _strand_aware_run_length(
    base: str,
    current: int,
    all_lengths: list[int],
    lp: list[int],
    lm: list[int],
    peer_long: dict[str, tuple[int, int, int, int]],
    peer_all: dict[str, tuple[int, int, int, int]],
    cur_mode_p: int,
    cur_mode_m: int,
) -> int:
    """Resolve strand-disagreeing homopolymer medians via the cleaner strand for ``base``."""
    pooled = _median_run_length(all_lengths, current)
    if len(lp) < _MIN_STRAND_VOTE_READS or len(lm) < _MIN_STRAND_VOTE_READS:
        return pooled
    mp = _median_run_length(lp, pooled)
    mm = _median_run_length(lm, pooled)
    if mp == mm:
        return pooled
    # Leave-one-out peer runs of the same base identify the non-stuttering strand in
    # strand-asymmetric chemistries (e.g. ONT R10 '-' for C runs, '+' for G runs).
    is_long = current >= _STRAND_PEER_LONG_MIN_LEN
    lm_p, lt_p, lm_m, lt_m = peer_long.get(base, (0, 0, 0, 0))
    if is_long:
        lm_p, lt_p, lm_m, lt_m = (
            lm_p - cur_mode_p,
            lt_p - len(lp),
            lm_m - cur_mode_m,
            lt_m - len(lm),
        )
    am_p, at_p, am_m, at_m = peer_all.get(base, (0, 0, 0, 0))
    am_p, at_p, am_m, at_m = am_p - cur_mode_p, at_p - len(lp), am_m - cur_mode_m, at_m - len(lm)
    if lt_p >= _MIN_STRAND_PEER_OBS and lt_m >= _MIN_STRAND_PEER_OBS:
        pur_p, pur_m = lm_p / lt_p, lm_m / lt_m
    elif at_p >= _MIN_STRAND_PEER_OBS and at_m >= _MIN_STRAND_PEER_OBS:
        pur_p, pur_m = am_p / at_p, am_m / at_m
    else:
        pur_p, pur_m = cur_mode_p / len(lp), cur_mode_m / len(lm)
    if pur_p - pur_m >= _MIN_STRAND_PURITY_DIFF:
        return mp
    if pur_m - pur_p >= _MIN_STRAND_PURITY_DIFF:
        return mm
    return pooled


def homopolymer_vote(
    cons: str,
    full: list[str],
    partial: list[str] | None = None,
    *,
    min_len: int,
    full_strands: list[str] | None = None,
    _projections_in: list[tuple[str, Columns, bool]] | None = None,
    threads: int = 1,
) -> tuple[str, int]:
    """Set each run (>= min_len) to the median run length of the reads covering it.

    Only reads that cover the run and observe it (``run_observation``) vote; a run
    with no such read keeps its length. Exact .5 median ties keep/round toward the
    current consensus length instead of biasing toward +1 insertions. When
    ``full_strands`` is provided and ``+``/``-`` medians disagree, the strand with
    higher modal purity across peer runs of the same base resolves the length.
    """
    runs = _runs(cons, min_len)
    if not runs or not (full or partial):
        return cons, 0
    projections = (
        _projections_in
        if _projections_in is not None
        else _projections(cons, full, partial or [], threads=threads)
    )
    use_strands = full_strands is not None and len(full_strands) == len(full)
    if not use_strands:
        out, pos, changes = [], 0, 0
        for start, end, base in runs:
            lengths = [
                obs
                for r, p, _ in projections
                if p.covers(start, end)
                and (obs := run_observation(r, p, cons, start, end)) is not None
            ]
            new_len = _median_run_length(lengths, end - start)
            out.append(cons[pos:start])
            out.append(base * new_len)
            changes += int(new_len != end - start)
            pos = end
        out.append(cons[pos:])
        return "".join(out), changes

    assert full_strands is not None
    run_rows: list[tuple[int, int, str, list[int], list[int], list[int], int, int]] = []
    peer_long: dict[str, list[int]] = {}
    peer_all: dict[str, list[int]] = {}
    for start, end, base in runs:
        all_lengths: list[int] = []
        lp: list[int] = []
        lm: list[int] = []
        for idx, (r, p, is_partial) in enumerate(projections):
            if (
                p.covers(start, end)
                and (obs := run_observation(r, p, cons, start, end)) is not None
            ):
                all_lengths.append(obs)
                if not is_partial and idx < len(full_strands):
                    st = full_strands[idx]
                    if st == "+":
                        lp.append(obs)
                    elif st == "-":
                        lm.append(obs)
        mp_cnt, mm_cnt = _mode_count(lp), _mode_count(lm)
        tot_all = peer_all.setdefault(base, [0, 0, 0, 0])
        tot_all[0] += mp_cnt
        tot_all[1] += len(lp)
        tot_all[2] += mm_cnt
        tot_all[3] += len(lm)
        if end - start >= _STRAND_PEER_LONG_MIN_LEN:
            tot_long = peer_long.setdefault(base, [0, 0, 0, 0])
            tot_long[0] += mp_cnt
            tot_long[1] += len(lp)
            tot_long[2] += mm_cnt
            tot_long[3] += len(lm)
        run_rows.append((start, end, base, all_lengths, lp, lm, mp_cnt, mm_cnt))

    peer_long_t = {b: (v[0], v[1], v[2], v[3]) for b, v in peer_long.items()}
    peer_all_t = {b: (v[0], v[1], v[2], v[3]) for b, v in peer_all.items()}
    out, pos, changes = [], 0, 0
    for start, end, base, all_lengths, lp, lm, mp_cnt, mm_cnt in run_rows:
        new_len = _strand_aware_run_length(
            base, end - start, all_lengths, lp, lm, peer_long_t, peer_all_t, mp_cnt, mm_cnt
        )
        out.append(cons[pos:start])
        out.append(base * new_len)
        changes += int(new_len != end - start)
        pos = end
    out.append(cons[pos:])
    return "".join(out), changes


def consensus_concordance(
    cons: str,
    full: list[str],
    partial: list[str] | None,
    *,
    _projections_in: list[tuple[str, Columns, bool]] | None = None,
    threads: int = 1,
) -> float:
    """Mean per-base concordance between the final consensus and its covering reads.

    For every consensus position, this is the fraction of covering reads whose base
    there agrees with the consensus; the returned value is that fraction averaged over
    every position of ``cons``. This is real hybrid read-support evidence -- how well,
    on average, the polished consensus is backed by the reads that built/polished it --
    unlike the ladder's ``classify.py`` per-repeat ``confidence``, which only scores
    structural fit against the repeat dictionary, is fed the same way regardless of
    engine, and so says nothing about the hybrid engine's own reconstruction evidence
    (see ``hybrid/allele_fields.py::allele_info``, which reports this alongside a
    ``classification_confidence_status`` marker).

    An earlier version of this evidence required *unanimous* per-``unit_bp``-block
    agreement; at the read depths the hybrid engine routinely reconstructs from
    (dozens to thousands of spanning reads), realistic per-base sequencing noise means
    at least one covering read disagrees somewhere in nearly every block, collapsing
    that stricter definition to ~0 regardless of how good the consensus actually is
    (confirmed on real reconstructed alleles). A per-position mean does not have that
    problem: it stays informative at any depth. A position with no covering read
    contributes 0 (fail-closed), matching the rest of this project's evidence handling.
    An empty consensus is that same "no evidence" case in the limit -- there is no
    reconstruction for any read to support -- so it also fails closed to 0.0 rather
    than a misleadingly perfect 1.0.
    """
    n = len(cons)
    if n == 0:
        return 0.0
    match = [0] * n
    cover = [0] * n
    projections = (
        _projections_in
        if _projections_in is not None
        else _projections(cons, full, partial or [], threads=threads)
    )
    for _read, proj, _is_partial in projections:
        pcols = proj.cols
        for pos in range(proj.first, proj.last):
            cover[pos] += 1
            if pcols[pos] == cons[pos]:
                match[pos] += 1
    return sum(match[i] / cover[i] if cover[i] else 0.0 for i in range(n)) / n


def _polish_core(
    cons: str,
    full: list[str],
    partial: list[str] | None,
    *,
    rounds: int,
    hp_vote: bool,
    insertion_majority_frac: float,
    hp_min_run: int,
    full_strands: list[str] | None = None,
    threads: int = 1,
) -> tuple[str, dict[str, Any], list[tuple[str, Columns, bool]] | None]:
    partial_list = partial or []
    info: dict[str, Any] = {"rounds": []}
    cached: list[tuple[str, Columns, bool]] | None = None
    for idx in range(rounds):
        if cached is None:
            cached = _projections(cons, full, partial_list, threads=threads)
        cons, changes = pileup_polish(
            cons,
            full,
            partial_list,
            insertion_majority_frac=insertion_majority_frac,
            _projections_in=cached,
            threads=threads,
        )
        if changes:
            cached = None
        hp = 0
        if hp_vote:
            if cached is None:
                cached = _projections(cons, full, partial_list, threads=threads)
            cons, hp = homopolymer_vote(
                cons,
                full,
                partial_list,
                min_len=hp_min_run,
                full_strands=full_strands,
                _projections_in=cached,
                threads=threads,
            )
            if hp:
                cached = None
        info["rounds"].append({"changes": changes, "hp_changes": hp})
        if changes == 0 and hp == 0:
            # Converged: identical inputs would produce identical zero-change rounds.
            for _ in range(rounds - idx - 1):
                info["rounds"].append({"changes": 0, "hp_changes": 0})
            break
    return cons, info, cached


def polish(
    cons: str,
    full: list[str],
    partial: list[str] | None = None,
    *,
    rounds: int,
    hp_vote: bool,
    insertion_majority_frac: float,
    hp_min_run: int,
    full_strands: list[str] | None = None,
    threads: int = 1,
) -> tuple[str, dict[str, Any]]:
    """Run ``rounds`` pileup rounds, each followed by an optional homopolymer vote."""
    cons, info, _cached = _polish_core(
        cons,
        full,
        partial,
        rounds=rounds,
        hp_vote=hp_vote,
        insertion_majority_frac=insertion_majority_frac,
        hp_min_run=hp_min_run,
        full_strands=full_strands,
        threads=threads,
    )
    return cons, info


def polish_with_projections(
    cons: str,
    full: list[str],
    partial: list[str] | None = None,
    *,
    rounds: int,
    hp_vote: bool,
    insertion_majority_frac: float,
    hp_min_run: int,
    full_strands: list[str] | None = None,
    threads: int = 1,
) -> tuple[str, dict[str, Any], float, dict[str, Columns]]:
    """Polish ``cons``, compute concordance, and return global ``Columns`` keyed by read seq."""
    cons, info, cached = _polish_core(
        cons,
        full,
        partial,
        rounds=rounds,
        hp_vote=hp_vote,
        insertion_majority_frac=insertion_majority_frac,
        hp_min_run=hp_min_run,
        full_strands=full_strands,
        threads=threads,
    )
    partial_list = partial or []
    if cached is None and cons and (full or partial_list):
        cached = _projections(cons, full, partial_list, threads=threads)
    concordance = consensus_concordance(
        cons, full, partial, _projections_in=cached, threads=threads
    )
    proj_map = {r: proj for r, proj, is_partial in (cached or ()) if not is_partial}
    return cons, info, concordance, proj_map


def polish_with_concordance(
    cons: str,
    full: list[str],
    partial: list[str] | None = None,
    *,
    rounds: int,
    hp_vote: bool,
    insertion_majority_frac: float,
    hp_min_run: int,
    full_strands: list[str] | None = None,
    threads: int = 1,
) -> tuple[str, dict[str, Any], float]:
    """Polish ``cons`` and compute ``consensus_concordance`` reusing converged projections."""
    cons, info, concordance, _proj_map = polish_with_projections(
        cons,
        full,
        partial,
        rounds=rounds,
        hp_vote=hp_vote,
        insertion_majority_frac=insertion_majority_frac,
        hp_min_run=hp_min_run,
        full_strands=full_strands,
        threads=threads,
    )
    return cons, info, concordance
