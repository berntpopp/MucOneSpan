"""S2: allele length peaks from spanning-read lengths with length-scaled windows.

``unit_bp`` (the MUC1 repeat-unit length) is never hardcoded here: callers derive it
from the loaded repeat dictionary (``Anchors.unit_bp``, see ``hybrid.spans``) and pass
it in explicitly, so this module has no biological or tuning constant of its own.
"""

from __future__ import annotations

import math
import statistics
from collections import Counter
from dataclasses import dataclass, field
from typing import Any, NamedTuple

from muc_one_span.hybrid.dimers import DimerCall, recognise_dimers
from muc_one_span.hybrid.smear import smear_test, smear_verdict
from muc_one_span.hybrid.spans import Anchors, SpanRead
from muc_one_span.settings import HybridSettings

GATE_RELEVANT_REJECTIONS = frozenset({"support_below_threshold", "max_alleles", "smear_ambiguous"})
SMEAR_REASONS = frozenset({"smear", "smear_ambiguous"})


@dataclass
class LengthPeak:
    """One accepted allele length peak and its spanning members."""

    center_bp: float
    support: int
    members: list[SpanRead] = field(default_factory=list)


@dataclass
class LengthModel:
    """Accepted peaks plus everything that was not used, so nothing is dropped silently.

    ``rejected`` holds one entry per rejected length-density maximum (``_entry``). It is
    bounded by the settings, not by depth: maxima are at least
    ``peak_min_separation_units`` apart within the spanning-read window of at most
    ``max_span_units``, so heavy smear adds reads to entries, never unboundedly many
    entries. Every entry is kept in the output (the audit trail); only the
    gate-relevant ones are named in the selection detail.
    """

    peaks: list[LengthPeak]
    rejected: list[dict[str, Any]]
    short_products: list[SpanRead]
    unassigned: list[SpanRead]
    total: int
    dimer_products: list[SpanRead] = field(default_factory=list)
    slippage_products: list[SpanRead] = field(default_factory=list)

    @property
    def unassigned_fraction(self) -> float:
        return len(self.unassigned) / self.total if self.total else 0.0

    @property
    def short_product_fraction(self) -> float:
        return len(self.short_products) / self.total if self.total else 0.0

    @property
    def dimer_product_fraction(self) -> float:
        return len(self.dimer_products) / self.total if self.total else 0.0

    @property
    def slippage_product_fraction(self) -> float:
        return len(self.slippage_products) / self.total if self.total else 0.0

    @property
    def gate_relevant_rejections(self) -> list[dict[str, Any]]:
        """Rejected candidates that may be a real allele (not smear or single-read noise)."""
        return [r for r in self.rejected if r["reason"] in GATE_RELEVANT_REJECTIONS]


def window_bp(length_bp: float, settings: HybridSettings, unit_bp: int) -> float:
    """Assignment half-window: grows with allele length (ONT span noise ~0.25 bp/unit)."""
    return settings.peak_window_base_bp + settings.peak_window_per_unit_bp * length_bp / unit_bp


def _density(lengths: list[float], settings: HybridSettings) -> tuple[list[float], list[float]]:
    """Gaussian kernel density on a settings-scaled grid; bandwidth grows with length."""
    if not lengths:
        return [], []
    margin = settings.kde_grid_margin_bp
    step = settings.kde_grid_step_bp
    lo, hi = min(lengths) - margin, max(lengths) + margin
    n_grid = int((hi - lo) / step)
    if n_grid <= 0:
        return [], []
    grid = [lo + step * i for i in range(n_grid)]
    dens = [0.0] * n_grid
    for value, weight in sorted(Counter(lengths).items()):
        bw = settings.kde_bandwidth_base_bp + settings.kde_bandwidth_per_bp * value
        reach = settings.kde_kernel_truncation_bw * bw
        first = max(0, int((value - reach - lo) / step))
        last = min(n_grid, int((value + reach - lo) / step) + 1)
        for i in range(first, last):
            # -0.5 * z**2 is the fixed Gaussian kernel exponent (defines the kernel
            # shape, not a tunable), so it stays a literal per the normal-density formula.
            dens[i] += weight * math.exp(-0.5 * ((grid[i] - value) / bw) ** 2)
    return grid, dens


def _count_within(lengths: list[float], c: float, w: float) -> int:
    return sum(abs(x - c) <= w for x in lengths)


class _SmearContext(NamedTuple):
    """Below-top smear region ``(lo, hi)``, its tested-candidate count (the correction
    family) and the top peak's support (``smear_guard_top_frac``)."""

    region: tuple[float, float]
    n_tests: int
    top_support: int


def _allele_min(c: float, top: float, n_total: int, settings: HybridSettings, unit: int) -> float:
    """Allele support threshold: ``max(min_peak_reads, frac * n_total)`` (far or near)."""
    far = abs(c - top) >= settings.peak_far_near_boundary_units * unit
    frac = settings.far_peak_min_frac if far else settings.near_peak_min_frac
    return max(settings.min_peak_reads, frac * n_total)


def smear_guarded(support: int, top_support: int, settings: HybridSettings) -> bool:
    """True when a candidate holds too many reads to be relabelled smear (Task 15i)."""
    return support >= settings.smear_guard_top_frac * top_support


def _smear_label(verdict: str) -> str | None:
    """Rejection reason for a smear-test verdict, or None when it is significant."""
    return {"smear": "smear", "borderline": "smear_ambiguous"}.get(verdict)


def _reason(
    c: float,
    top: float,
    support: int,
    n_kept: int,
    lengths: list[float],
    settings: HybridSettings,
    unit_bp: int,
    ctx: _SmearContext,
) -> str | None:
    """None when the candidate is accepted, else the rejection reason.

    Below-top candidates (more than ``smear_short_product_units`` below the top peak)
    first face the smear significance test (``hybrid.smear``, C4.2 fix round 4):
    not significant -> silent 'smear', whatever the absolute read count (smear debris
    grows with depth); in the configured borderline band around alpha ->
    'smear_ambiguous' (gate-relevant). A candidate with at least
    ``smear_guard_top_frac`` of the top peak's reads is never smear-tested (Task 15i).
    Significant and guarded candidates, and every candidate that is not below-top,
    then need ``support >= max(min_peak_reads, frac * n_total)`` -- total depth, not
    the top peak's own support (spec S2: "n_min, f_far/near * N") -- else
    'support_below_threshold' (gate-relevant).
    """
    if support <= settings.rejected_peak_noise_reads:
        return "noise"
    allele_min = _allele_min(c, top, len(lengths), settings, unit_bp)
    if c < ctx.region[1] and not smear_guarded(support, ctx.top_support, settings):
        window = window_bp(c, settings, unit_bp)
        test = smear_test(c, window, lengths, ctx.region, settings, unit_bp)
        label = _smear_label(smear_verdict(test.p_value, ctx.n_tests, settings))
        if label is not None:
            return label
    if support < allele_min:
        return "support_below_threshold"
    return "max_alleles" if n_kept >= 2 else None


class _Selection(NamedTuple):
    """Accepted peak centres (top first), their supports and the rejected candidates."""

    kept: list[float]
    support: dict[float, int]
    rejected: list[tuple[float, dict[str, Any]]]


def _select(lengths: list[float], settings: HybridSettings, unit_bp: int) -> _Selection:
    """Pick up to two allele peaks from the length KDE; every other maximum is rejected."""
    if not lengths:
        return _Selection([], {}, [])
    grid, dens = _density(lengths, settings)
    maxima = [
        i for i in range(1, len(grid) - 1) if dens[i] >= dens[i - 1] and dens[i] > dens[i + 1]
    ]
    maxima.sort(key=lambda i: -dens[i])
    centers: list[float] = []
    min_sep = settings.peak_min_separation_units * unit_bp
    for i in maxima:  # keep maxima at least ~peak_min_separation_units apart (stay separable)
        if all(abs(grid[i] - c) >= min_sep for c in centers):
            centers.append(grid[i])
    if not centers:
        # Degenerate flat/zero-margin grid (e.g. kde_grid_margin_bp=0 with equal lengths).
        fallback = (
            grid[max(range(len(grid)), key=lambda i: dens[i])]
            if grid
            else float(statistics.median(lengths))
        )
        centers = [fallback]
    support = {c: _count_within(lengths, c, window_bp(c, settings, unit_bp)) for c in centers}
    top = max(centers, key=lambda c: support[c])
    if support[top] < settings.min_peak_reads:
        rejected_low = [
            (
                c,
                _entry(
                    c,
                    support[c],
                    "noise"
                    if support[c] <= settings.rejected_peak_noise_reads
                    else "support_below_threshold",
                    unit_bp,
                ),
            )
            for c in sorted(centers, key=lambda c: -support[c])
        ]
        return _Selection([], support, rejected_low)
    # Below-top smear region: from the shortest observable span to just below the top peak.
    region = (
        min(min(lengths), settings.min_span_units * unit_bp),
        top - settings.smear_short_product_units * unit_bp,
    )
    # Only candidates actually subjected to smear_test join the Bonferroni family.
    n_tests = sum(
        1
        for c in centers
        if c != top
        and c < region[1]
        and support[c] > settings.rejected_peak_noise_reads
        and not smear_guarded(support[c], support[top], settings)
    )
    kept: list[float] = [top]
    rejected: list[tuple[float, dict[str, Any]]] = []
    ctx = _SmearContext(region, n_tests, support[top])
    for c in sorted(centers, key=lambda c: -support[c]):
        if c == top:
            continue
        reason = _reason(c, top, support[c], len(kept), lengths, settings, unit_bp, ctx)
        if reason is None:
            kept.append(c)
            continue
        entry = _entry(c, support[c], reason, unit_bp)
        if reason in SMEAR_REASONS:
            entry["smear_region"] = "below_top"
        rejected.append((c, entry))
    return _Selection(kept, support, rejected)


def _entry(c: float, support: int, reason: str, unit_bp: int) -> dict[str, Any]:
    """A rejected candidate. ``units`` is on the allele ``length`` scale: the motif 1..9
    span (the fixed repeats included, no flanking sequence) in repeat units, as
    ``observed_length_candidates`` and each allele's ``length``."""
    return {
        "center_bp": round(c, 1),
        "units": round(c / unit_bp),
        "support": support,
        "reason": reason,
    }


def _inter_allele_smear(
    sel: _Selection, lengths: list[float], settings: HybridSettings, unit_bp: int
) -> None:
    """Smear-test the candidates between the alleles when the shorter one is the top.

    Same test and verdict bands as the below-top region (``hybrid.smear``), over the
    region from the shorter allele's window edge to ``smear_short_product_units`` below
    the longer allele, with the tested candidates as the correction family. Only
    ``support_below_threshold`` candidates are re-judged (a ``max_alleles`` third peak
    is never relabelled) and never one guarded by ``smear_guard_top_frac`` of the top
    allele's reads; a significant candidate keeps its gate-relevant reason.
    """
    if len(sel.kept) < 2 or sel.kept[0] != min(sel.kept):
        return
    shorter, longer = sorted(sel.kept)
    region = (
        shorter + window_bp(shorter, settings, unit_bp),
        longer - settings.smear_short_product_units * unit_bp,
    )
    top_support = max(sel.support[c] for c in sel.kept)
    tested = [
        (c, entry)
        for c, entry in sel.rejected
        if entry["reason"] == "support_below_threshold"
        and region[0] < c < region[1]
        and not smear_guarded(entry["support"], top_support, settings)
    ]
    for c, entry in tested:
        window = window_bp(c, settings, unit_bp)
        test = smear_test(c, window, lengths, region, settings, unit_bp)
        verdict = smear_verdict(test.p_value, len(tested), settings)
        if verdict != "significant":
            entry["reason"] = "smear" if verdict == "smear" else "smear_ambiguous"
            entry["smear_region"] = "inter_allele"


def _near(center: float, others: list[float], settings: HybridSettings, unit: int) -> bool:
    return any(abs(center - o) <= window_bp(o, settings, unit) for o in others)


def _without_dimers(
    spans: list[SpanRead], sel: _Selection, settings: HybridSettings, anchors: Anchors
) -> tuple[list[SpanRead], _Selection, DimerCall]:
    """Remove recognised dimer products (``hybrid.dimers``) and refit the peaks.

    Every spanning read may be a dimer product, including one that fell in an accepted
    peak's window (a peak made of dimer reads is not an allele). The refit is used only
    when it keeps every parent of an explained pair and adds no peak that the first fit
    did not accept; otherwise the dimer explanation is dropped and the first fit stands
    (fail closed). A peak that loses its dimer reads is re-judged on its remaining reads.
    """
    unit = anchors.unit_bp
    peaks = [(c, window_bp(c, settings, unit), sel.support[c]) for c in sel.kept]
    call = recognise_dimers(spans, peaks, anchors, settings)
    if not call.reads:
        return spans, sel, call
    dimer_ids = {id(s) for s in call.reads}
    rest = [s for s in spans if id(s) not in dimer_ids]
    if not rest:
        return spans, sel, DimerCall([], [], [])
    refit = _select([float(s.length) for s in rest], settings, unit)
    new_peak = any(not _near(c, sel.kept, settings, unit) for c in refit.kept)
    lost_parent = any(not _near(p, refit.kept, settings, unit) for p in call.parents)
    if new_peak or lost_parent:
        return spans, sel, DimerCall([], [], [])
    return rest, refit, call


def fit_length_model(
    spans: list[SpanRead], settings: HybridSettings, anchors: Anchors
) -> LengthModel:
    """Pick up to two allele peaks; report rejected peaks, short products, unassigned reads.

    Dimer products (``dimer_recognition``) are removed before the final fit and never
    join a peak; smear between the alleles is tested when ``smear_test_inter_allele``.
    """
    if not spans:
        return LengthModel([], [], [], [], 0)
    unit_bp = anchors.unit_bp
    total = len(spans)
    sel = _select([float(s.length) for s in spans], settings, unit_bp)
    dimers = DimerCall([], [], [])
    if settings.dimer_recognition and sel.kept:
        spans, sel, dimers = _without_dimers(spans, sel, settings, anchors)
    if settings.smear_test_inter_allele:
        _inter_allele_smear(sel, [float(s.length) for s in spans], settings, unit_bp)
    rejected = [entry for _, entry in sel.rejected] + dimers.entries
    if not sel.kept:
        return LengthModel([], rejected, [], list(spans), total, dimers.reads)
    peaks = [LengthPeak(c, sel.support[c]) for c in sorted(sel.kept)]
    short_products: list[SpanRead] = []
    unassigned: list[SpanRead] = []
    shortest = peaks[0].center_bp
    short_cutoff = settings.smear_short_product_units * unit_bp
    for sp in spans:
        dist = [abs(sp.length - p.center_bp) for p in peaks]
        j = min(range(len(peaks)), key=lambda k: dist[k])
        if dist[j] <= window_bp(peaks[j].center_bp, settings, unit_bp):
            peaks[j].members.append(sp)
        elif sp.length < shortest - short_cutoff:
            short_products.append(sp)
        else:
            unassigned.append(sp)
    return LengthModel(peaks, rejected, short_products, unassigned, total, dimers.reads)
