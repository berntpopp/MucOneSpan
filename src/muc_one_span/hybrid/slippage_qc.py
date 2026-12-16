"""Single-pass shadow and flank-band heterogeneity QC for PCR slippage verification.

Reuses ``phase_sites.features(..., clean=..., impure=...)`` and strand-aware
``run_minor.run_minor_sites`` over up to ``phase_max_site_reads`` reads to detect
stacked pathogenic mosaics across all four mutation classes:
  - column SNPs / multi-base deletions (``delGCCCA``, ``del18_31``),
  - insertion slots (``dupA``, ``ins16bp``, ``ins25bp``, ``insA_pos54``),
  - clean homopolymer run minorities (``dupC``, ``insCCCC``, ``insC_pos23``), and
  - bounded-impure within-run minorities (``insG``, ``delinsAT``, ``insG_pos54``).

When random-unit WT PCR slippage creates frame-preserving repeat-type SNPs
(``allow_col_snps=True`` and ``col_hits > 2``), candidate indel/run events are
verified by their carrier reads' repeat-unit length via ``segment_vntr_unit_bounds``
so canonical 60-bp repeat shifts (net length 60 bp) never false-alarm while every
frameshift mosaic (+1/+4/+16/+25/-5/-14 bp) is caught.
"""

from __future__ import annotations

import math
import random
import statistics
from bisect import bisect_right
from collections import Counter, defaultdict
from collections.abc import Sequence
from dataclasses import replace
from typing import Any, NamedTuple

from muc_one_span.hybrid.align import Columns
from muc_one_span.hybrid.known_events import KnownEventSites
from muc_one_span.hybrid.phase_sites import Site, features, site_counts
from muc_one_span.hybrid.run_minor import CLEAN, length_aware_share_bound, run_minor_sites
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.muc1_fs import segment_vntr_unit_bounds
from muc_one_span.settings import HybridSettings

SLIPPAGE_MIN_VERIFY_READS = 3
SLIPPAGE_SMALL_SHADOW_MAX = 20
SLIPPAGE_WIDE_RUN_ONLY_MIN = 25
SLIPPAGE_RUN_MINOR_MIN_RATIO = 2.5
SLIPPAGE_RUN_MINOR_STRONG_RATIO = 5.0
SLIPPAGE_RUN_MINOR_ALPHA = 0.05
_ISOLATED_LONG_RUN_MIN_LEN = 8  # matches run_minor._CANONICAL_EXTRAP_MAX_LEN
_UNIT_PAD_BP = 5


class ShadowHet(NamedTuple):
    """Heterogeneity verdict over a shadow or flank read group."""

    col_hits: int
    flagged: bool


def _minor_floor(tot: int, settings: HybridSettings) -> int:
    """Minimum minor-read count at depth ``tot`` (3 below 20 reads, ``phase_min_minor_reads`` above)."""
    base = (
        SLIPPAGE_MIN_VERIFY_READS
        if tot < SLIPPAGE_SMALL_SHADOW_MAX
        else settings.phase_min_minor_reads
    )
    return max(base, math.ceil(settings.het_af_min * tot))


def _run_span_len(
    proj: Columns,
    st: int,
    en: int,
    left_run_base: str | None = None,
    right_run_base: str | None = None,
) -> int:
    """Read bases spanning consensus run ``[st, en)``, excluding adjacent-run boundary stutter."""
    left = proj.t2q[st - 1] + 1 if st > 0 else proj.t2q[st]
    if left_run_base and st > 0:
        ins_st = proj.ins.get(st, "")
        left += len(ins_st) - len(ins_st.lstrip(left_run_base))
    right = proj.t2q[en]
    if right_run_base:
        ins_en = proj.ins.get(en, "")
        right -= len(ins_en) - len(ins_en.rstrip(right_run_base))
    return max(0, right - left)


def _impure_frameshift_idxs(
    projs: Sequence[Columns],
    impure: list[dict[Site, int]],
    site: Site,
    ref_len: int,
    cons_len: int,
    left_run_base: str | None = None,
    right_run_base: str | None = None,
) -> list[int]:
    """Read indices where a bounded-impure run changes length by a non-multiple of 3."""
    st, en = site[1], site[1] + ref_len
    if st == 0 or en >= cons_len:
        return []
    return [
        i
        for i, row in enumerate(impure)
        if site in row
        and projs[i].covers(st, en)
        and (_run_span_len(projs[i], st, en, left_run_base, right_run_base) - ref_len) % 3 != 0
    ]


def _loo_peer_median(rate: float, observed: Sequence[float], n_class: int) -> float:
    others = list(observed)
    if rate in others:
        others.remove(rate)
    zeros = max(0, (n_class - 1) - len(others))
    return float(statistics.median([0.0] * zeros + others)) if (zeros + len(others)) else 0.0


def _clean_run_excess(
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    wide_only_above: int | None = None,
) -> list[tuple[Site, int, int, float, float]]:
    """Return ``(site, ref_len, obs_len, rate, bg)`` for clean minors exceeding peer background."""
    clean_counts: dict[Site, Counter[int]] = {site: Counter() for site in meta}
    for row in clean:
        for site, obs_len in row.items():
            clean_counts[site][obs_len] += 1

    clean_peers: dict[tuple[str, int, int], list[float]] = defaultdict(list)
    base_peers: dict[tuple[str, int], list[float]] = defaultdict(list)
    clean_classes: Counter[tuple[str, int]] = Counter()
    base_classes: Counter[str] = Counter()
    for site, (base, ref_len) in meta.items():
        c_tot = sum(clean_counts[site].values())
        if c_tot > 0:
            clean_classes[(base, ref_len)] += 1
            base_classes[base] += 1
        if c_tot >= SLIPPAGE_MIN_VERIFY_READS:
            for obs_len, cnt in clean_counts[site].items():
                if obs_len != ref_len:
                    rate = cnt / c_tot
                    delta = obs_len - ref_len
                    clean_peers[(base, ref_len, delta)].append(rate)
                    base_peers[(base, delta)].append(rate)

    af_min = settings.het_af_min
    bg_win = settings.phase_run_bg_window
    wide_only = wide_only_above is not None and len(clean) >= wide_only_above
    hits: list[tuple[Site, int, int, float, float]] = []
    for site, (base, ref_len) in meta.items():
        c_tot = sum(clean_counts[site].values())
        if c_tot < SLIPPAGE_MIN_VERIFY_READS:
            continue
        floor = _minor_floor(c_tot, settings)
        n_cls = clean_classes[(base, ref_len)]
        for obs_len, cnt in clean_counts[site].items():
            delta = obs_len - ref_len
            if delta == 0 or cnt < floor:
                continue
            if wide_only and abs(delta) <= bg_win:
                continue
            if n_cls < 2 and ref_len > _ISOLATED_LONG_RUN_MIN_LEN and delta < 0:
                continue
            rate = cnt / c_tot
            if n_cls >= 2:
                bg = _loo_peer_median(rate, clean_peers[(base, ref_len, delta)], n_cls)
            else:
                bg = _loo_peer_median(rate, base_peers[(base, delta)], base_classes[base])
            if rate >= max(SLIPPAGE_RUN_MINOR_MIN_RATIO * bg, af_min):
                hits.append((site, ref_len, obs_len, rate, bg))
    return hits


def _small_or_impure_run_hit(
    cons_len: int,
    projs: Sequence[Columns],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    impure: list[dict[Site, int]],
    settings: HybridSettings,
) -> bool:
    """Peer-normalized minor-run check for clean run excess and length-changing impure runs."""
    if _clean_run_excess(meta, clean, settings, wide_only_above=SLIPPAGE_WIDE_RUN_ONLY_MIN):
        return True

    clean_totals = Counter(site for row in clean for site in row)
    raw_impure_counts = Counter(site for row in impure for site in row)
    # Filter impure observations to length-changing frameshifts ((seg_len - ref_len) % 3 != 0)
    # so random single-base substitutions inside G3/C4/C7 do not false-fire on small WT shadows.
    run_before = {st: b for (_k, st), (b, _rl) in meta.items()}
    run_after = {st + rl: b for (_k, st), (b, rl) in meta.items()}
    impure_counts: Counter[Site] = Counter()
    for site, (_base, ref_len) in meta.items():
        if raw_impure_counts.get(site, 0) < SLIPPAGE_MIN_VERIFY_READS:
            continue
        impure_counts[site] = len(
            _impure_frameshift_idxs(
                projs,
                impure,
                site,
                ref_len,
                cons_len,
                run_after.get(site[1]),
                run_before.get(site[1] + ref_len),
            )
        )

    impure_peers: dict[tuple[str, int], list[float]] = defaultdict(list)
    base_impure_peers: dict[str, list[float]] = defaultdict(list)
    bounded_classes: Counter[tuple[str, int]] = Counter()
    base_bounded: Counter[str] = Counter()
    per_site: list[tuple[str, int, int, int]] = []
    for site, (base, ref_len) in meta.items():
        i_tot = impure_counts.get(site, 0)
        b_tot = clean_totals.get(site, 0) + raw_impure_counts.get(site, 0)
        per_site.append((base, ref_len, i_tot, b_tot))
        if b_tot > 0:
            bounded_classes[(base, ref_len)] += 1
            base_bounded[base] += 1
        if b_tot >= SLIPPAGE_MIN_VERIFY_READS and i_tot:
            rate = i_tot / b_tot
            impure_peers[(base, ref_len)].append(rate)
            base_impure_peers[base].append(rate)

    af_min = settings.het_af_min
    for base, ref_len, i_tot, b_tot in per_site:
        if b_tot >= SLIPPAGE_MIN_VERIFY_READS and i_tot >= _minor_floor(b_tot, settings):
            rate = i_tot / b_tot
            n_cls = bounded_classes[(base, ref_len)]
            if n_cls >= 2:
                bg = _loo_peer_median(rate, impure_peers[(base, ref_len)], n_cls)
            else:
                bg = _loo_peer_median(rate, base_impure_peers[base], base_bounded[base])
            if rate >= max(SLIPPAGE_RUN_MINOR_MIN_RATIO * bg, af_min):
                return True
    return False


def _shifted_band_frameshift_hit(
    cons: str,
    projs: Sequence[Columns],
    strands: list[str],
    feats: list[dict[Site, Any]],
    counts: dict[Site, Counter[Any]],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    impure: list[dict[Site, int]],
    settings: HybridSettings,
    unit_bp: int,
    known: KnownEventSites,
    repeat_seqs: set[str] | None,
    benign_repeats: set[int],
) -> bool:
    """Detect frameshift mosaics inside a random-unit-shifted WT flank band via carrier unit delta."""
    bounds = (
        segment_vntr_unit_bounds(cons, repeat_seqs, unit_len=unit_bp)
        if repeat_seqs
        else list(range(0, len(cons) + 1, unit_bp))
    )
    if not bounds or bounds[-1] != len(cons):
        bounds.append(len(cons))
    if len(bounds) < 2:
        return False

    def med_carrier_unit_delta(pos: int, idxs: Sequence[int]) -> int:
        u_idx = max(0, min(len(bounds) - 2, bisect_right(bounds, pos) - 1))
        u_lo, u_hi = bounds[u_idx], bounds[u_idx + 1]
        # Pad only when pos sits right on a repeat boundary (avoids slicing neighbor C7 runs).
        pad_lo = max(0, u_lo - _UNIT_PAD_BP) if pos <= u_lo + 1 else u_lo
        pad_hi = min(len(cons), u_hi + _UNIT_PAD_BP) if pos >= u_hi - 1 else u_hi
        extra = (u_lo - pad_lo) + (pad_hi - u_hi)
        carrier_set = set(idxs)
        c_spans: list[int] = []
        nc_spans: list[int] = []
        for i, proj in enumerate(projs):
            if proj.covers(pad_lo, pad_hi):
                span = (proj.t2q[pad_hi] - proj.t2q[pad_lo]) - extra
                (c_spans if i in carrier_set else nc_spans).append(span)
        if not c_spans:
            return 0
        ref_med = statistics.median(nc_spans) if nc_spans else float(unit_bp)
        return round(statistics.median(c_spans) - ref_med)

    def near_benign(pos: int) -> bool:
        if not benign_repeats:
            return False
        rep = max(1, bisect_right(bounds, pos))
        return any(abs(rep - bi) <= 1 for bi in benign_repeats)

    # 1. Insertion slots (dupA, ins16bp, ins25bp, insA_pos54) and multi-base deletions (delGCCCA, del18_31).
    del_cols = {
        pos
        for (kind, pos), c in counts.items()
        if kind == "col"
        and (tot := sum(c.values())) >= SLIPPAGE_MIN_VERIFY_READS
        and c.get("-", 0) >= _minor_floor(tot, settings)
    }
    for (kind, pos), c in counts.items():
        tot = sum(c.values())
        if tot < SLIPPAGE_MIN_VERIFY_READS:
            continue
        floor = _minor_floor(tot, settings)
        if kind == "ins" and tot - c.get("", 0) >= floor:
            idxs = [i for i, row in enumerate(feats) if row.get(("ins", pos), "") != ""]
            delta = med_carrier_unit_delta(pos, idxs)
            if delta > 0 and delta % 3 != 0 and not near_benign(pos):
                return True
        elif kind == "col" and pos in del_cols:
            idxs = [i for i, row in enumerate(feats) if row.get(("col", pos)) == "-"]
            delta = med_carrier_unit_delta(pos, idxs)
            if (
                delta <= -2
                and delta % 3 != 0
                and (delta <= -4 or (pos - 1) in del_cols or (pos + 1) in del_cols)
                and not near_benign(pos)
            ):
                return True

    band_floor = _minor_floor(len(clean), settings)

    # 2. Length-changing bounded-impure runs (insG, delinsAT, insG_pos54).
    impure_counts = Counter(site for row in impure for site in row)
    clean_totals = Counter(site for row in clean for site in row)
    run_before = {st: b for (_k, st), (b, _rl) in meta.items()}
    run_after = {st + rl: b for (_k, st), (b, rl) in meta.items()}
    for site, (_base, rlen) in meta.items():
        i_tot = impure_counts.get(site, 0)
        b_tot = clean_totals.get(site, 0) + i_tot
        if b_tot < SLIPPAGE_MIN_VERIFY_READS or i_tot < band_floor or near_benign(site[1]):
            continue
        idxs = _impure_frameshift_idxs(
            projs,
            impure,
            site,
            rlen,
            len(cons),
            run_after.get(site[1]),
            run_before.get(site[1] + rlen),
        )
        if len(idxs) >= band_floor:
            delta = med_carrier_unit_delta(site[1], idxs)
            if delta > 0 and delta % 3 != 0:
                return True

    # 3. Clean run lengthenings (+1 mod 3) via strand-aware run_minor_sites or shared peer-excess check.
    for entry in run_minor_sites(clean, strands, meta, settings, known, impure=None):
        if (
            entry["observation"] == CLEAN
            and entry["minor"] > entry["major"]
            and (entry["minor"] - entry["major"]) % 3 != 0
        ):
            site = entry["site"]
            if not near_benign(site[1]):
                idxs = [i for i, row in enumerate(clean) if row.get(site) == entry["minor"]]
                delta = med_carrier_unit_delta(site[1], idxs)
                if delta > 0 and delta % 3 != 0:
                    return True

    for site, ref_len, obs_len, rate, bg in _clean_run_excess(meta, clean, settings):
        if obs_len <= ref_len or (obs_len - ref_len) % 3 == 0 or near_benign(site[1]):
            continue
        idxs = [i for i, row in enumerate(clean) if row.get(site) == obs_len]
        if len(idxs) < band_floor:
            continue
        if (
            len(clean) >= SLIPPAGE_WIDE_RUN_ONLY_MIN
            and obs_len - ref_len <= settings.phase_run_bg_window
        ):
            bnd = length_aware_share_bound(
                clean,
                strands,
                meta,
                site,
                (ref_len, obs_len),
                settings.phase_run_minor_alpha,
                settings,
            )
            if (
                bnd is None or bnd < settings.phase_run_minor_min_share
            ) and rate < SLIPPAGE_RUN_MINOR_STRONG_RATIO * max(bg, 0.02):
                continue
        delta = med_carrier_unit_delta(site[1], idxs)
        if delta > 0 and delta % 3 != 0:
            return True
    return False


def shadow_heterogeneity(
    cons: str,
    reads: Sequence[SpanRead],
    settings: HybridSettings,
    unit_bp: int,
    *,
    known: KnownEventSites | None = None,
    repeat_seqs: set[str] | None = None,
    allow_col_snps: bool = False,
    benign_repeats: set[int] | None = None,
    seed_offset: int = 0,
) -> ShadowHet:
    """Single-pass heterogeneity check reusing ``phase_sites.features`` and ``run_minor_sites``."""
    if not reads:
        return ShadowHet(0, False)
    ordered = sorted(reads, key=lambda sp: (sp.name, sp.seq))
    cap = min(settings.phase_max_site_reads, len(ordered))
    sampled = (
        ordered
        if len(ordered) <= cap
        else random.Random(settings.seed + seed_offset).sample(ordered, cap)
    )
    seqs = [sp.seq for sp in sampled]
    strands = [sp.strand for sp in sampled]
    clean: list[dict[Site, int]] = []
    impure: list[dict[Site, int]] = []
    projs: list[Columns] = []
    feats, meta = features(cons, seqs, settings, clean=clean, impure=impure, projections=projs)
    counts = site_counts(feats)
    min_r = settings.phase_min_minor_reads

    col_hits = 0
    ins_hit = False
    for (kind, pos), c in counts.items():
        tot = sum(c.values())
        if not tot:
            continue
        req = _minor_floor(tot, settings)
        if kind == "col":
            for base, cnt in c.most_common():
                if base == cons[pos]:
                    continue
                if cnt / tot >= settings.qc_residual_af or cnt >= req:
                    col_hits += 1
                break
        elif kind == "ins" and tot - c.get("", 0) >= req:
            ins_hit = True

    known_ev = known if known is not None else KnownEventSites()
    # Relax alpha to 0.05 for 20-70-read shadow QC (fails closed to INCONCLUSIVE, never PATHOGENIC).
    shadow_settings = (
        settings
        if settings.phase_run_minor_alpha >= SLIPPAGE_RUN_MINOR_ALPHA
        else replace(settings, phase_run_minor_alpha=SLIPPAGE_RUN_MINOR_ALPHA)
    )

    if allow_col_snps and col_hits > 2:
        if len(sampled) < SLIPPAGE_MIN_VERIFY_READS:
            return ShadowHet(col_hits, False)
        hit = _shifted_band_frameshift_hit(
            cons,
            projs,
            strands,
            feats,
            counts,
            meta,
            clean,
            impure,
            shadow_settings,
            unit_bp,
            known_ev,
            repeat_seqs,
            benign_repeats or set(),
        )
        return ShadowHet(col_hits, hit)

    if (not allow_col_snps and col_hits > 0) or ins_hit:
        return ShadowHet(col_hits, True)
    if not meta:
        return ShadowHet(col_hits, False)

    if len(sampled) >= min_r and run_minor_sites(
        clean, strands, meta, shadow_settings, known_ev, impure=impure
    ):
        return ShadowHet(col_hits, True)
    if _small_or_impure_run_hit(len(cons), projs, meta, clean, impure, settings):
        return ShadowHet(col_hits, True)
    return ShadowHet(col_hits, False)
