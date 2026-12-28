"""S4 site table: per-read alleles at consensus sites, candidate sites and site events.

Ported from the prototype ``hetsplit.py`` (``site_table``, ``candidate_sites``) with two
spec-S4 additions: a candidate must show no strand bias (a strand-bias test, not a
per-strand AF floor, so unbiased imbalanced heterozygotes pass), and features that touch on
the consensus (adjacent columns, a homopolymer run and its neighbouring column, an
insertion slot and its neighbouring column) are merged into one event, so one sequence
change never counts as two linked sites. Since Task 15l the insertion slots next to a
run are recorded too (without the run's own base, which lengthens the run), and
``features`` can return each read's clean run observations for the run-minority tier
(``run_minor``), and its bounded but impure ones (another base inside the run).

Every tunable is a validated ``HybridSettings`` field taken from the ``settings``
argument; nothing is defaulted from ``DEFAULT_SETTINGS``.
"""

from __future__ import annotations

import math
import statistics
from collections import Counter
from collections.abc import Sequence
from typing import Any

from muc_one_span.hybrid.align import (
    Columns,
    RunFast,
    Site,
    SiteSpecs,
    build_site_specs,
    cigar_run_obs,
    extract_cols_ins,
    global_columns,
    iter_projected_map,
    tally_pairs,
)
from muc_one_span.hybrid.allele_fields import project_flank_features
from muc_one_span.hybrid.polish import _runs, extract_run_obs, read_run_length
from muc_one_span.hybrid.run_strand import ShiftProfileTable, run_mixture
from muc_one_span.hybrid.stats import binom_upper_tail
from muc_one_span.settings import HybridSettings

_DEFAULT_GLOBAL_COLUMNS = global_columns

AF_DECIMALS = 3  # reporting precision of a site's allele fraction (format, not a tunable)
GAP = "-"  # deletion symbol in projected columns (``align.Columns``)
# Event grid (structural): column p sits at GRID_COLUMN * p and the insertion slot
# before column p half a column earlier, so features touch when <= one column apart.
GRID_COLUMN = 2
Meta = dict[Site, tuple[str, int]]
_EMPTY_COUNTER: Counter[Any] = Counter()
_DNA_BASES = frozenset({"A", "C", "G", "T"})
FLANK_KINDS = frozenset({"flank_left", "flank_right"})
_FLANK_MIN_DEPTH = 5
_FLANK_NOISE_RATE = 0.05
_FLANK_BINOM_ALPHA = 0.0005
_FLANK_MIN_MEAN_PHRED = 8.0
_FLANK_RIGHT_GRID_BASE = 1_000_000


def _extract_vntr_row(
    read: str,
    cons: str,
    proj: Columns,
    specs: SiteSpecs,
    *,
    want_clean: bool = False,
    want_impure: bool = False,
    want_diffs: bool = False,
) -> tuple[dict[Site, Any], dict[Site, int], dict[Site, int], list[tuple[Site, Any]]]:
    f, diffs = extract_cols_ins(cons, proj, specs, want_diffs=want_diffs)
    run_fast = specs[6]
    if not (want_clean or want_impure):
        pt2q = proj.t2q
        for key, s, e, b, _lb, _rb in run_fast:
            rval = read_run_length(read, pt2q, s, e, b)
            f[key] = rval
            if want_diffs:
                diffs.append((key, rval))
        return f, {}, {}, diffs
    c_row, i_row = extract_run_obs(
        read, proj, run_fast, f, want_clean, want_impure, diffs_out=diffs if want_diffs else None
    )
    return f, c_row, i_row, diffs


def features(
    cons: str,
    reads: Sequence[str],
    settings: HybridSettings,
    *,
    clean: list[dict[Site, int]] | None = None,
    impure: list[dict[Site, int]] | None = None,
    projections: list[Columns] | None = None,
    counts_out: dict[Site, Counter[Any]] | None = None,
    threads: int = 1,
    span_reads: Sequence[Any] | None = None,
    flank_anchors: bool = True,
    flank_refs: tuple[str, str] | None = None,
    flank_quals: list[dict[Site, int]] | None = None,
) -> tuple[list[dict[Site, Any]], Meta]:
    """Per-read alleles at every column, insertion slot and homopolymer-run site.

    A run site's allele is the longest stretch of the run's base around it
    (``read_run_length``), so a read that lost a bounding base reports the merged stretch.
    That is kept deliberately: every run-site floor and tier (candidate sites, the Task
    15g/15i tiers, ``phase_run_minor_min_share``) was calibrated on it, and the
    length-precise uses (evidence, stutter profiles, the run-minority bound) read
    ``polish.run_observation`` instead. When ``clean`` is given, each read also appends its
    clean run observations (``polish.run_observation``: both bounding bases kept, nothing
    but the run's base between them), keyed by run site; a read that does not observe a run
    cleanly has no entry for it (Task 15l, ``run_minor``). When ``impure`` is given, each
    read also appends the site-table length of every run it keeps both bounding bases of but
    does not observe cleanly (another base inside the run: ``polish.run_bounded``); the
    run-minority tier compares it with the known-event run signatures (insG and
    delinsAT split an X unit's C7 run). When ``projections`` is given, each read's
    ``align.Columns`` projection is appended so callers can reuse the single alignment pass.
    """
    specs = build_site_specs(cons, _runs(cons, settings.phase_run_min_len))
    want_clean, want_impure, keep_projs, want_diffs = (
        clean is not None,
        impure is not None,
        projections is not None,
        counts_out is not None,
    )

    def _worker(
        read: str, c: str
    ) -> tuple[
        Columns | None, dict[Site, Any], dict[Site, int], dict[Site, int], list[tuple[Site, Any]]
    ]:
        proj = global_columns(read, c)
        f, c_row, i_row, diffs = _extract_vntr_row(
            read,
            c,
            proj,
            specs,
            want_clean=want_clean,
            want_impure=want_impure,
            want_diffs=want_diffs,
        )
        return (proj if keep_projs else None, f, c_row, i_row, diffs)

    feats: list[dict[Site, Any]] = []
    raw_counts: dict[Site, dict[Any, int]] = {}
    for _read, (proj, f, c_row, i_row, diffs) in iter_projected_map(
        cons,
        reads,
        _worker,
        threads,
        copy_result=lambda t: (t[0], t[1].copy(), t[2].copy(), t[3].copy(), t[4]),
    ):
        if projections is not None and proj is not None:
            projections.append(proj)
        if clean is not None:
            clean.append(c_row)
        if impure is not None:
            impure.append(i_row)
        if want_diffs:
            tally_pairs(raw_counts, diffs)
        feats.append(f)
    if span_reads is not None and flank_anchors:
        f_rows, q_rows = project_flank_features(span_reads, flank_refs=flank_refs, threads=threads)
        for f, f_row in zip(feats, f_rows, strict=True):
            if f_row:
                f.update(f_row)
                if want_diffs:
                    tally_pairs(raw_counts, f_row.items())
        if flank_quals is not None:
            flank_quals.extend(q_rows)
    elif flank_quals is not None:
        flank_quals.extend({} for _ in reads)
    if counts_out is not None and reads:
        n_reads = len(reads)
        for site, default in specs[2].items():
            d = raw_counts.get(site)
            if d is None:
                raw_counts[site] = {default: n_reads}
            elif (rem := n_reads - sum(d.values())) > 0:
                d[default] = d.get(default, 0) + rem
        counts_out.update({site: Counter(d) for site, d in raw_counts.items()})
    return feats, {key: (b, e - s) for key, s, e, b in specs[5]}


def run_observations(
    cons: str,
    reads: Sequence[str],
    settings: HybridSettings,
    *,
    threads: int = 1,
) -> tuple[list[dict[Site, int]], list[dict[Site, int]]]:
    """Per-read clean and bounded-impure homopolymer-run observations without col/ins dicts."""
    n_cons = len(cons)
    run_fast: list[RunFast] = [
        (("run", s), s, e, b, cons[s - 1] if s > 0 else None, cons[e] if e < n_cons else None)
        for s, e, b in _runs(cons, settings.phase_run_min_len)
    ]
    use_cigar = global_columns is _DEFAULT_GLOBAL_COLUMNS
    rows = [
        pair
        for _read, pair in iter_projected_map(
            cons,
            reads,
            (lambda r, c: cigar_run_obs(r, c, run_fast, want_impure=True))
            if use_cigar
            else (
                lambda r, c: extract_run_obs(r, global_columns(r, c), run_fast, None, True, True)
            ),
            threads,
            copy_result=lambda t: (t[0].copy(), t[1].copy()),
        )
    ]
    return [c for c, _i in rows], [i for _c, i in rows]


def selected_features(
    cons: str,
    reads: Sequence[str],
    wanted: set[Site],
    settings: HybridSettings,
    *,
    threads: int = 1,
    span_reads: Sequence[Any] | None = None,
    flank_anchors: bool = True,
    flank_refs: tuple[str, str] | None = None,
) -> list[dict[Site, Any]]:
    """Per-read alleles restricted to the requested ``wanted`` sites (identical to ``features``)."""
    if any(kind not in FLANK_KINDS for kind, _pos in wanted):
        specs = build_site_specs(cons, _runs(cons, settings.phase_run_min_len), wanted)
        feats = [
            f
            for _read, f in iter_projected_map(
                cons,
                reads,
                lambda r, c: _extract_vntr_row(r, c, global_columns(r, c), specs)[0],
                threads,
                copy_result=dict.copy,
            )
        ]
    else:
        feats = [{} for _ in reads]
    if span_reads is not None and flank_anchors and any(k in FLANK_KINDS for k, _ in wanted):
        f_rows, _q_rows = project_flank_features(
            span_reads, wanted=wanted, flank_refs=flank_refs, threads=threads
        )
        for f, f_row in zip(feats, f_rows, strict=True):
            if f_row:
                f.update(f_row)
    return feats


def site_counts(feats: list[dict[Site, Any]]) -> dict[Site, Counter[Any]]:
    """Per site, how many reads show each allele."""
    raw: dict[Site, dict[Any, int]] = {}
    for f in feats:
        tally_pairs(raw, f.items())
    return {site: Counter(d) for site, d in raw.items()}


def modal_meta(counts: dict[Site, Counter[Any]], meta: Meta) -> Meta:
    """Run sites keyed to their most frequently observed length, not the draft's.

    A POA draft can carry a run one base short or long (heavy stutter); taking such a
    run's draft length as its true length would make its reads look like stutter and
    poison the background and stutter profiles of every run it is a peer of. The
    reads' modal length is the run's best length estimate. Runs no read observes keep
    their draft length.
    """
    return {
        site: (base, counts[site].most_common(1)[0][0] if counts.get(site) else length)
        for site, (base, length) in meta.items()
    }


def _run_background(
    counts: dict[Site, Counter[Any]], meta: Meta, window: int
) -> dict[Site, dict[int, float]]:
    """Per run site, the noise fraction of reads reporting each nearby run length x.

    The background is the median, over the *other* runs of the same base and length, of
    the fraction of reads showing the same length shift (leave-one-out: a heterozygous
    run must not be its own background, which it would be if its length is unique in
    the consensus). With no such peer, the other runs of the same base are used; with
    none at all the background is 0 and only het_af_min applies.
    """
    shifts: dict[Site, dict[int, float]] = {}
    for site, (_base, length) in meta.items():
        c = counts.get(site, _EMPTY_COUNTER)
        tot = sum(c.values()) or 1
        shifts[site] = {
            d: c.get(length + d, 0) / tot
            for d in range(-window, window + 1)
            if d and length + d >= 0
        }
    out: dict[Site, dict[int, float]] = {}
    for site, (base, length) in meta.items():
        others = [s for s, (b, _n) in meta.items() if s != site and b == base]
        peers = [s for s in others if meta[s][1] == length] or others
        out[site] = {}
        for d in shifts[site]:
            vals = [shifts[p][d] for p in peers if d in shifts[p]]
            out[site][length + d] = statistics.median(vals) if vals else 0.0
    return out


def _run_minor(
    c: Counter[Any],
    major: Any,
    noise: dict[Any, float],
    settings: HybridSettings,
    multiplier: float,
) -> tuple[Any, int] | None:
    """Best-scoring run length among all that clear max(het_af_min, multiplier * background).

    ``multiplier`` is ``phase_run_bg_multiplier`` for a candidate site and
    ``phase_run_safety_multiplier`` for the NEGATIVE-blocking tier (``run_excess_sites``).
    """
    tot = sum(c.values())
    best: tuple[float, Any, int] | None = None
    for allele, n in c.items():
        if allele == major or n < settings.phase_min_minor_reads:
            continue
        bg = multiplier * noise.get(allele, 0.0)
        if n / tot >= max(settings.het_af_min, bg) and (best is None or n / tot - bg > best[0]):
            best = (n / tot - bg, allele, n)
    return None if best is None else (best[1], best[2])


def _column_minor(c: Counter[Any], major: Any, settings: HybridSettings) -> tuple[Any, int] | None:
    """The top non-major allele if it clears het_af_min (gap alleles need more)."""
    rest = [(a, n) for a, n in c.most_common() if a != major]
    if not rest or rest[0][1] < settings.phase_min_minor_reads:
        return None
    minor, n_minor = rest[0]
    af, af_min = n_minor / sum(c.values()), settings.het_af_min
    if af < af_min or (GAP in (major, minor) and af < settings.phase_gap_af_factor * af_min):
        return None
    return minor, n_minor


def _depletion_p(n_minor: int, n_strand: int, minor_total: int, total: int) -> float:
    """One-sided Fisher exact p: P(<= n_minor minor reads among n_strand strand reads).

    Hypergeometric lower tail of the allele x strand 2x2 table, conditional on its
    margins (``total`` reads of which ``minor_total`` carry the minor allele).
    """
    lo = max(0, n_strand - (total - minor_total))
    tail = sum(
        math.comb(minor_total, i) * math.comb(total - minor_total, n_strand - i)
        for i in range(lo, n_minor + 1)
    )
    return tail / math.comb(total, n_strand)


def _absent_on_a_strand(
    feats: list[dict[Site, Any]], strands: list[str], site: Site, minor: Any, s: HybridSettings
) -> tuple[bool, dict[str, list[int]]]:
    """(minor absent from a strand with >= hp_min_strand_reads reads, strand tally)."""
    tally: dict[str, list[int]] = {}
    for f, strand in zip(feats, strands, strict=True):
        if site in f:
            t = tally.setdefault(strand, [0, 0])
            t[0] += 1
            t[1] += f[site] == minor
    absent = any(m == 0 and n >= s.hp_min_strand_reads for n, m in tally.values())
    return absent, tally


def _column_consistent(
    feats: list[dict[Site, Any]], strands: list[str], site: Site, minor: Any, s: HybridSettings
) -> bool:
    """False when a column/insertion site's minor allele shows strand bias.

    Biased means: the minor is absent from a strand with >= hp_min_strand_reads reads,
    or a one-sided Fisher exact test finds it depleted on a strand at
    phase_strand_bias_alpha. An unbiased imbalanced heterozygote passes.
    """
    absent, tally = _absent_on_a_strand(feats, strands, site, minor, s)
    total = sum(t[0] for t in tally.values())
    minor_total = sum(t[1] for t in tally.values())
    return not absent and all(
        _depletion_p(m, n, minor_total, total) >= s.phase_strand_bias_alpha
        for n, m in tally.values()
    )


def _run_consistent(
    feats: list[dict[Site, Any]],
    strands: list[str],
    meta: Meta,
    site: Site,
    pick: tuple[int, int],
    s: HybridSettings,
    *,
    table: ShiftProfileTable | None = None,
) -> bool:
    """False when a run site's minor length is stutter or strand-biased (``run_strand``).

    ``pick`` is (major, minor) length. The site is kept only when the minor is observed
    on every strand with >= hp_min_strand_reads reads, its stutter-deconvolved mixture
    weight reaches het_af_min, and the stutter-aware strand test is not significant at
    phase_strand_bias_alpha (strand-asymmetric stutter is not strand bias). A run
    whose base forms no other run in the consensus has no stutter model and is tested
    like a column.
    """
    base = meta[site][0]
    if not any(b == base for p, (b, _n) in meta.items() if p != site):
        # No other run of this base: its stutter cannot be modelled (background 0 in
        # _run_background), so the column rules apply to the observed lengths.
        return _column_consistent(feats, strands, site, pick[1], s)
    if _absent_on_a_strand(feats, strands, site, pick[1], s)[0]:
        return False
    weight, p = run_mixture(feats, strands, meta, site, pick, s, table=table)
    return weight >= s.het_af_min and p >= s.phase_strand_bias_alpha


def _flank_minor(c: Counter[Any], major: Any, settings: HybridSettings) -> tuple[Any, int] | None:
    if major not in _DNA_BASES:
        return None
    tot = sum(c.values())
    if tot < _FLANK_MIN_DEPTH:
        return None
    rest = [(a, n) for a, n in c.most_common() if a != major and a in _DNA_BASES]
    if not rest or rest[0][1] < settings.phase_min_minor_reads:
        return None
    minor, n_minor = rest[0]
    if n_minor / tot < settings.het_af_min:
        return None
    if binom_upper_tail(n_minor, tot, _FLANK_NOISE_RATE) > _FLANK_BINOM_ALPHA:
        return None
    return minor, n_minor


def _flank_qual_ok(
    feats: list[dict[Site, Any]],
    flank_quals: list[dict[Site, int]] | None,
    site: Site,
    minor: Any,
) -> bool:
    if flank_quals is None:
        return True
    qs = [
        fq[site]
        for f, fq in zip(feats, flank_quals, strict=True)
        if f.get(site) == minor and site in fq
    ]
    return not qs or (sum(qs) / len(qs) >= _FLANK_MIN_MEAN_PHRED)


def candidates(
    feats: list[dict[Site, Any]],
    strands: list[str],
    meta: Meta,
    settings: HybridSettings,
    *,
    counts: dict[Site, Counter[Any]] | None = None,
    flank_quals: list[dict[Site, int]] | None = None,
) -> list[dict[str, Any]]:
    """Strand-consistent sites whose minor allele clears the run/column noise rules."""
    site_cnt = counts if counts is not None else site_counts(feats)
    modal = modal_meta(site_cnt, meta)
    bg = _run_background(site_cnt, modal, settings.phase_run_bg_window)
    shift_table: ShiftProfileTable | None = None
    out = []
    for site, c in site_cnt.items():
        major, _ = c.most_common(1)[0]
        if site[0] == "run":
            pick = _run_minor(c, major, bg[site], settings, settings.phase_run_bg_multiplier)
            if pick is not None and shift_table is None:
                shift_table = ShiftProfileTable(feats, strands, modal, settings)
            keep = pick is not None and _run_consistent(
                feats, strands, modal, site, (major, pick[0]), settings, table=shift_table
            )
        elif site[0] in FLANK_KINDS:
            pick = _flank_minor(c, major, settings)
            keep = (
                pick is not None
                and _flank_qual_ok(feats, flank_quals, site, pick[0])
                and _column_consistent(feats, strands, site, pick[0], settings)
            )
        else:
            pick = _column_minor(c, major, settings)
            keep = pick is not None and _column_consistent(feats, strands, site, pick[0], settings)
        if pick is None or not keep:
            continue
        tot = sum(c.values())
        out.append(
            {
                "site": site,
                "major": major,
                "minor": pick[0],
                "af": round(pick[1] / tot, AF_DECIMALS),
                "n": tot,
            }
        )
    return out


def run_excess_sites(
    feats: list[dict[Site, Any]],
    meta: Meta,
    settings: HybridSettings,
    *,
    counts: dict[Site, Counter[Any]] | None = None,
) -> list[dict[str, Any]]:
    """Run sites whose minor length clears the lower safety floor (Task 15g).

    The floor is ``max(het_af_min, phase_run_safety_multiplier * background)`` with the
    same leave-one-out peer background as a candidate site, but with none of the
    candidate's other tests (split floor, stutter-deconvolved weight, strand bias).
    A site here is never split on or scored as an event; the engine uses it only to
    keep an unsplit equal-length peak from a negative call, because a heterozygous run
    below the split floor (heavy stutter at a true longer run) would otherwise merge
    both alleles into one consensus. Largest excess over the floor first.
    """
    site_cnt = counts if counts is not None else site_counts(feats)
    modal = modal_meta(site_cnt, meta)
    bg = _run_background(site_cnt, modal, settings.phase_run_bg_window)
    mult = settings.phase_run_safety_multiplier
    out = []
    for site, c in site_cnt.items():
        if site[0] != "run":
            continue
        major, _ = c.most_common(1)[0]
        pick = _run_minor(c, major, bg[site], settings, mult)
        if pick is None:
            continue
        tot = sum(c.values())
        excess = pick[1] / tot - mult * bg[site].get(pick[0], 0.0)
        out.append(
            (
                excess,
                {
                    "site": site,
                    "major": major,
                    "minor": pick[0],
                    "af": round(pick[1] / tot, AF_DECIMALS),
                    "n": tot,
                },
            )
        )
    out.sort(key=lambda item: (-item[0], item[1]["site"]))
    return [site for _excess, site in out]


def strand_biased_sites(
    feats: list[dict[Site, Any]],
    strands: list[str],
    meta: Meta,
    settings: HybridSettings,
    *,
    counts: dict[Site, Counter[Any]] | None = None,
) -> list[dict[str, Any]]:
    """Column and insertion sites refused as candidates only for strand bias (Task 15i).

    Their minor allele clears the candidate floor (``_column_minor``: het_af_min, gap
    alleles phase_gap_af_factor x het_af_min, phase_min_minor_reads) but fails the
    strand test (``_column_consistent``). A heterozygous insertion next to a stuttering
    homopolymer run is such a site: a carrier read whose run lost a base can align the
    inserted base into the run, so the insertion is under-counted on the strand with
    heavier stutter. A site here is never split on or scored as an event; the engine
    uses it only to keep an unsplit equal-length peak from a negative call. Run sites
    are not tested here: the run-site safety tier (``run_excess_sites``) covers them.
    Largest allele fraction first.
    """
    site_cnt = counts if counts is not None else site_counts(feats)
    out = []
    for site, c in site_cnt.items():
        if site[0] == "run" or site[0] in FLANK_KINDS:
            continue
        major, _ = c.most_common(1)[0]
        pick = _column_minor(c, major, settings)
        if pick is None or _column_consistent(feats, strands, site, pick[0], settings):
            continue
        tot = sum(c.values())
        out.append(
            {
                "site": site,
                "major": major,
                "minor": pick[0],
                "af": round(pick[1] / tot, AF_DECIMALS),
                "n": tot,
            }
        )
    out.sort(key=lambda site: (-site["af"], site["site"]))
    return out


def top_site(sites: list[dict[str, Any]]) -> dict[str, Any]:
    """The most balanced site (largest af * (1 - af)); the reference for orientation."""
    return max(sites, key=lambda s: (s["af"] * (1 - s["af"]), s["site"]))


def _grid_span(site: Site, meta: Meta) -> tuple[int, int]:
    kind, pos = site
    if kind == "run":
        return GRID_COLUMN * pos, GRID_COLUMN * (pos + meta[site][1] - 1)
    if kind == "flank_left":
        grid = -GRID_COLUMN * pos
        return grid, grid
    if kind == "flank_right":
        grid = _FLANK_RIGHT_GRID_BASE + GRID_COLUMN * pos
        return grid, grid
    grid = GRID_COLUMN * pos - (GRID_COLUMN // 2 if kind == "ins" else 0)
    return grid, grid


def events(sites: list[dict[str, Any]], meta: Meta) -> list[list[int]]:
    """Indices of ``sites`` grouped into events of touching features, in consensus order."""
    order = sorted(range(len(sites)), key=lambda i: _grid_span(sites[i]["site"], meta))
    out: list[list[int]] = []
    hi = 0
    for i in order:
        lo, end = _grid_span(sites[i]["site"], meta)
        if out and lo - hi <= GRID_COLUMN:
            out[-1].append(i)
            hi = max(hi, end)
        else:
            out.append([i])
            hi = end
    return out
