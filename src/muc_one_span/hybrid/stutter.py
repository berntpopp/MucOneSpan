"""Run-length-aware homopolymer stutter background (Task 15f).

Stutter depends on the run length: a longer run is misread by one base more often.
A homopolymer event is scored as a mixture of two alleles, the event run length and
the no-event run length (``evidence._homopolymer_support``), and each allele is
convolved with the per-strand stutter profile of **its own** length.

A profile is an observed-length distribution (index = observed run length, capped at
``hp_max_run_len``), smoothed with ``hp_background_pseudocount``. For one base and one
strand, the profile of a length is chosen in this order (``hp_stutter_model =
"length"``):

1. **Measured**: the observations at the sample's own peer runs of that base and
   length (the event run is left out), when there are at least
   ``hp_stutter_min_class_runs`` such runs and ``hp_stutter_min_class_reads`` clean
   observations on the strand.
2. **Extrapolated** from the two measured lengths nearest to it (ties to the shorter):
   each observed-minus-true error value follows its own geometric trend in run
   length (log-linear), with a per-base growth factor capped to
   ``[1 / hp_stutter_max_growth, hp_stutter_max_growth]``, and the result is
   renormalised. Between two measured lengths this interpolates.
3. **Shifted**: the single measured length's profile moved to this length.
4. Otherwise the pre-15f rule: the no-event allele uses whatever its own length's
   peer runs show, and the event allele that profile shifted by the event.

A length whose peer runs are enough but whose observations on a strand are fewer
than ``hp_stutter_min_class_reads`` is treated as unmeasured on that strand: a
profile from so few reads is dominated by the pseudocount (nearly uniform), which
makes the two alleles harder to tell apart, whereas rules 2-4 build on well-measured
lengths and the identifiability guard below.

**Identifiability guard.** An event-allele profile that is not measured (rules 2-3)
may put at most ``hp_stutter_max_event_confusion`` of its mass on the no-event run
length; otherwise that strand falls back to rule 4 (the shift model). Saturating
stutter (real ONT "+" reads: deletion 10% at C6, 26% at C7, but 21% at a true C8)
would otherwise extrapolate to a C8 allele read as C7 about as often as C8, and a
wild-type/dupC mixture would pass as a pure dupC.

Lengths are per base; there is no pooling across bases. ``hp_stutter_model =
"shift"`` is the pre-15f model (rule 4 for both alleles). Every tunable is a
validated ``HybridSettings`` field.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Callable

from muc_one_span.hybrid.align import Columns
from muc_one_span.hybrid.polish import _runs, run_observation
from muc_one_span.settings import HybridSettings

Profile = dict[str, list[float]]
STRANDS = ("+", "-")
# A homopolymer run has at least two bases (definition, not a tunable).
MIN_RUN = 2
_EMPTY_COUNTER: Counter[int] = Counter()


def smooth(counter: Counter[int], s: HybridSettings) -> list[float]:
    """Observed-length distribution with ``hp_background_pseudocount`` per length."""
    size = s.hp_max_run_len + 1
    tot = sum(counter.values())
    pseudo = s.hp_background_pseudocount
    return [(counter.get(i, 0) + pseudo) / (tot + pseudo * size) for i in range(size)]


def shift(p: list[float], d: int) -> list[float]:
    """Move a profile by ``d`` bases (edge entries repeat), renormalised."""
    cap = len(p) - 1
    q = [p[min(max(i - d, 0), cap)] for i in range(len(p))]
    total = sum(q)
    return [x / total for x in q]


def class_counts(
    cons: str,
    reads: list[tuple[str, str, Columns]],
    base: str,
    length: int,
    exclude: int,
    s: HybridSettings,
) -> tuple[int, dict[str, Counter[int]]]:
    """(peer runs, per-strand observed lengths) at consensus runs of ``base`` x ``length``.

    The run containing ``exclude`` (the event run) is left out, and so is every read
    that does not observe a run cleanly (``run_observation``); observations above
    ``hp_max_run_len`` are capped.
    """
    runs = [
        (st, e)
        for st, e, b in _runs(cons, length)
        if b == base and e - st == length and not st <= exclude < e
    ]
    per: defaultdict[str, Counter[int]] = defaultdict(Counter)
    for strand in STRANDS:
        _ = per[strand]
    cap = s.hp_max_run_len
    for seq, strand, proj in reads:
        c = per[strand]
        for st, e in runs:
            observed = run_observation(seq, proj, cons, st, e)
            if observed is not None:
                c[observed if observed < cap else cap] += 1
    return len(runs), dict(per)


def length_profile(
    measured: dict[int, list[float]], length: int, max_growth: float
) -> list[float] | None:
    """Profile of ``length`` from the measured lengths (rules 1-3), None without any.

    Extrapolation aligns the two nearest measured profiles by error value (each moved
    to ``length``) and grows each error value's share geometrically from the second to
    the first, at a per-base factor capped to ``[1 / max_growth, max_growth]``. A share
    that is zero at the nearest length stays zero; one that is zero only at the second
    grows at the cap.
    """
    if length in measured:
        return measured[length]
    near = sorted(measured, key=lambda m: (abs(m - length), m))
    if not near:
        return None
    first = shift(measured[near[0]], length - near[0])
    if len(near) == 1:
        return first
    second = shift(measured[near[1]], length - near[1])
    span = near[0] - near[1]
    raw = []
    for a, b in zip(first, second, strict=True):
        if a <= 0:
            raw.append(0.0)
            continue
        # a / b is infinite for b = 0: the cap in the direction of the trend.
        per_base = (a / b) ** (1 / span) if b > 0 else max_growth if span > 0 else 0.0
        per_base = min(max(per_base, 1 / max_growth), max_growth)
        raw.append(a * per_base ** (length - near[0]))
    total = sum(raw)
    return [x / total for x in raw]


Measured = Callable[[int], list[float] | None]


def nearest_profile(measured: Measured, length: int, s: HybridSettings) -> list[float] | None:
    """Rules 1-3 for one base and strand; None when no length of the base is measured.

    ``measured(m)`` returns the smoothed profile of length ``m`` when that length is
    measured (enough peer runs and clean observations on the strand), else None. The
    measured lengths nearest to ``length`` (ties to the shorter) are searched until
    ``length`` itself or two lengths are found (``length_profile``).
    """
    found: dict[int, list[float]] = {}
    order = sorted(range(MIN_RUN, s.hp_max_run_len + 1), key=lambda m: (abs(m - length), m))
    for m in order:
        p = measured(m)
        if p is not None:
            found[m] = p
            if m == length or len(found) == 2:
                break
    return length_profile(found, length, s.hp_stutter_max_growth)


def event_profile(
    measured: Measured, none_profile: list[float], event_len: int, none_len: int, s: HybridSettings
) -> list[float]:
    """Profile of the event length, with the identifiability guard (module docstring).

    A measured event length is used as is; an unmeasured one (rules 2-3) only when it
    puts at most ``hp_stutter_max_event_confusion`` of its mass on ``none_len``;
    otherwise (and when no length is measured) the no-event profile moved to the event
    length (rule 4). That fallback is only as good as ``none_profile``: when the
    no-event length is itself unmeasured, ``none_profile`` is the caller's smoothed
    (possibly empty, pseudocount-only) class profile, so the fallback is an
    extrapolation too. For MUC1 dupC the no-event length (C7) is always measured
    (several C7 runs per allele); a custom dictionary may not have that property.
    """
    memo: dict[int, list[float] | None] = {}

    def cached(m: int) -> list[float] | None:
        if m not in memo:
            memo[m] = measured(m)
        return memo[m]

    fallback = shift(none_profile, event_len - none_len)
    candidate = nearest_profile(cached, event_len, s)
    if candidate is None:
        return fallback
    if cached(event_len) is not None or (
        candidate[min(none_len, len(candidate) - 1)] <= s.hp_stutter_max_event_confusion
    ):
        return candidate
    return fallback


def allele_profiles_from_counts(
    counts: Callable[[int], tuple[int, dict[str, Counter[int]]]],
    run: tuple[int, int, str, int],
    strands: set[str],
    s: HybridSettings,
) -> tuple[Profile, Profile]:
    """Build (event, no-event) profiles from a ``length -> (n_runs, per_strand_counts)`` lookup."""
    start, end, _base, d = run
    _ = start
    event_len = end - start
    none_len = event_len - d

    def measured_on(strand: str) -> Measured:
        memo: dict[int, list[float] | None] = {}

        def measured(length: int) -> list[float] | None:
            if length in memo:
                return memo[length]
            n_runs, per = counts(length)
            c = per.get(strand, _EMPTY_COUNTER)
            if (
                n_runs < s.hp_stutter_min_class_runs
                or sum(c.values()) < s.hp_stutter_min_class_reads
            ):
                memo[length] = None
            else:
                memo[length] = smooth(c, s)
            return memo[length]

        return measured

    _n, per_none = counts(none_len)
    names = sorted({*STRANDS, *per_none, *strands})
    none = {st: smooth(per_none.get(st, _EMPTY_COUNTER), s) for st in names}
    event = {st: shift(p, d) for st, p in none.items()}
    if s.hp_stutter_model == "shift":
        return event, none
    for st in sorted(strands):
        measured = measured_on(st)
        none[st] = nearest_profile(measured, none_len, s) or none[st]
        event[st] = event_profile(measured, none[st], event_len, none_len, s)
    return event, none


def allele_profiles(
    cons: str,
    reads: list[tuple[str, str, Columns]],
    run: tuple[int, int, str, int],
    strands: set[str],
    s: HybridSettings,
) -> tuple[Profile, Profile]:
    """(event, no-event) per-strand profiles of a homopolymer event run.

    ``run`` is ``(start, end, base, shift)`` from ``evidence.homopolymer_event_run``;
    the event allele has the consensus run length and the no-event allele that length
    minus ``shift``. Profiles are built for ``STRANDS`` and every strand in
    ``strands``; only strands in ``strands`` (those with event observations) search
    for measured lengths.
    """
    start, _end, base, _d = run
    cache: dict[int, tuple[int, dict[str, Counter[int]]]] = {}

    def counts(length: int) -> tuple[int, dict[str, Counter[int]]]:
        if length not in cache:
            cache[length] = class_counts(cons, reads, base, length, start, s)
        return cache[length]

    return allele_profiles_from_counts(counts, run, strands, s)
