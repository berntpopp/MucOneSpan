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
from typing import Any, NamedTuple

from muc_one_span.hybrid.align import Columns, project
from muc_one_span.hybrid.known_events import KnownEventSites
from muc_one_span.hybrid.phase_sites import Site, features, site_counts
from muc_one_span.hybrid.run_minor import CLEAN, run_minor_sites
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.muc1_fs import segment_vntr_unit_bounds
from muc_one_span.settings import HybridSettings

SLIPPAGE_MIN_VERIFY_READS = 3
SLIPPAGE_SMALL_SHADOW_MAX = 20
SLIPPAGE_RUN_MINOR_MIN_RATIO = 2.5
_UNIT_PAD_BP = 5


class ShadowHet(NamedTuple):
    """Heterogeneity verdict over a shadow or flank read group."""

    col_hits: int
    flagged: bool


def _loo_peer_median(rate: float, observed: Sequence[float], n_class: int) -> float:
    others = list(observed)
    if rate in others:
        others.remove(rate)
    zeros = max(0, (n_class - 1) - len(others))
    return float(statistics.median([0.0] * zeros + others)) if (zeros + len(others)) else 0.0


def _small_or_impure_run_hit(
    cons: str,
    seqs: list[str],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    impure: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    check_clean: bool,
) -> bool:
    """Peer-normalized minor-run check for small shadows (<20 reads) and novel impure runs."""
    clean_counts: dict[Site, Counter[int]] = {site: Counter() for site in meta}
    for row in clean:
        for site, obs_len in row.items():
            clean_counts[site][obs_len] += 1
    raw_impure_counts = Counter(site for row in impure for site in row)

    # Filter impure observations to length-changing frameshifts ((seg_len - ref_len) % 3 != 0)
    # so random single-base substitutions inside G3/C4/C7 do not false-fire on small WT shadows.
    projs: list[Columns] | None = None
    impure_counts: Counter[Site] = Counter()
    for site, (_base, ref_len) in meta.items():
        if raw_impure_counts.get(site, 0) < SLIPPAGE_MIN_VERIFY_READS:
            continue
        st, en = site[1], site[1] + ref_len
        if st == 0 or en >= len(cons):
            continue
        if projs is None:
            projs = [project(seq, cons) for seq in seqs]
        impure_counts[site] = sum(
            1
            for i, row in enumerate(impure)
            if site in row
            and projs[i].covers(st, en)
            and ((projs[i].t2q[en] - projs[i].t2q[st]) - ref_len) % 3 != 0
        )

    clean_peers: dict[tuple[str, int, int], list[float]] = defaultdict(list)
    impure_peers: dict[tuple[str, int], list[float]] = defaultdict(list)
    clean_classes: Counter[tuple[str, int]] = Counter()
    bounded_classes: Counter[tuple[str, int]] = Counter()
    per_site: list[tuple[Site, str, int, int, int, int]] = []

    for site, (base, ref_len) in meta.items():
        c_tot = sum(clean_counts[site].values())
        i_tot = impure_counts.get(site, 0)
        b_tot = c_tot + raw_impure_counts.get(site, 0)
        per_site.append((site, base, ref_len, c_tot, i_tot, b_tot))
        clean_classes[(base, ref_len)] += int(c_tot > 0)
        bounded_classes[(base, ref_len)] += int(b_tot > 0)
        if check_clean and c_tot >= SLIPPAGE_MIN_VERIFY_READS:
            for obs_len, cnt in clean_counts[site].items():
                if obs_len != ref_len:
                    clean_peers[(base, ref_len, obs_len - ref_len)].append(cnt / c_tot)
        if b_tot >= SLIPPAGE_MIN_VERIFY_READS and i_tot:
            impure_peers[(base, ref_len)].append(i_tot / b_tot)

    af_min = settings.het_af_min
    for site, base, ref_len, c_tot, i_tot, b_tot in per_site:
        if check_clean and c_tot >= SLIPPAGE_MIN_VERIFY_READS:
            min_c = max(SLIPPAGE_MIN_VERIFY_READS, math.ceil(af_min * c_tot))
            n_cls = clean_classes[(base, ref_len)]
            for obs_len, cnt in clean_counts[site].items():
                if obs_len != ref_len and cnt >= min_c:
                    rate = cnt / c_tot
                    bg = _loo_peer_median(
                        rate, clean_peers[(base, ref_len, obs_len - ref_len)], n_cls
                    )
                    if rate >= max(SLIPPAGE_RUN_MINOR_MIN_RATIO * bg, af_min):
                        return True
        if b_tot >= SLIPPAGE_MIN_VERIFY_READS and i_tot:
            floor = (
                SLIPPAGE_MIN_VERIFY_READS
                if b_tot < SLIPPAGE_SMALL_SHADOW_MAX
                else settings.phase_min_minor_reads
            )
            if i_tot >= max(floor, math.ceil(af_min * b_tot)):
                rate = i_tot / b_tot
                bg = _loo_peer_median(
                    rate, impure_peers[(base, ref_len)], bounded_classes[(base, ref_len)]
                )
                if rate >= max(SLIPPAGE_RUN_MINOR_MIN_RATIO * bg, af_min):
                    return True
    return False


def _shifted_band_frameshift_hit(
    cons: str,
    seqs: list[str],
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
    """Detect frameshift mosaics inside a random-unit-shifted WT flank band via carrier unit len."""
    min_r = settings.phase_min_minor_reads
    af_min = settings.het_af_min
    bounds = (
        segment_vntr_unit_bounds(cons, repeat_seqs, unit_len=unit_bp)
        if repeat_seqs
        else list(range(0, len(cons) + 1, unit_bp))
    )
    if not bounds or bounds[-1] != len(cons):
        bounds.append(len(cons))
    if len(bounds) < 2:
        return False

    projs: list[Columns] | None = None

    def get_projs() -> list[Columns]:
        nonlocal projs
        if projs is None:
            projs = [project(seq, cons) for seq in seqs]
        return projs

    def med_carrier_unit_len(pos: int, idxs: Sequence[int]) -> int:
        u_idx = max(0, min(len(bounds) - 2, bisect_right(bounds, pos) - 1))
        u_lo, u_hi = bounds[u_idx], bounds[u_idx + 1]
        # Pad only when pos sits right on a repeat boundary (avoids slicing neighbor C7 runs).
        pad_lo = max(0, u_lo - _UNIT_PAD_BP) if pos <= u_lo + 1 else u_lo
        pad_hi = min(len(cons), u_hi + _UNIT_PAD_BP) if pos >= u_hi - 1 else u_hi
        extra = (u_lo - pad_lo) + (pad_hi - u_hi)
        ps = get_projs()
        lens = [
            (ps[i].t2q[pad_hi] - ps[i].t2q[pad_lo]) - extra
            for i in idxs
            if ps[i].covers(pad_lo, pad_hi)
        ]
        if not lens:
            return unit_bp
        med = statistics.median(lens)
        if med > unit_bp:
            return math.ceil(med)
        if med < unit_bp:
            return math.floor(med)
        return unit_bp

    def near_benign(pos: int) -> bool:
        if not benign_repeats:
            return False
        rep = max(1, bisect_right(bounds, pos))
        return any(abs(rep - bi) <= 1 for bi in benign_repeats)

    # 1. Insertion slots (dupA, ins16bp, ins25bp, insA_pos54) and multi-base deletions (delGCCCA, del18_31).
    for (kind, pos), c in counts.items():
        tot = sum(c.values())
        if tot < min_r:
            continue
        floor = max(min_r, math.ceil(af_min * tot))
        if kind == "ins" and tot - c.get("", 0) >= floor:
            idxs = [i for i, row in enumerate(feats) if row.get(("ins", pos), "") != ""]
            ulen = med_carrier_unit_len(pos, idxs)
            if ulen != unit_bp and ulen % 3 != 0 and not near_benign(pos):
                return True
        elif kind == "col" and c.get("-", 0) >= floor:
            idxs = [i for i, row in enumerate(feats) if row.get(("col", pos)) == "-"]
            ulen = med_carrier_unit_len(pos, idxs)
            if ulen <= unit_bp - 2 and ulen % 3 != 0 and not near_benign(pos):
                return True

    # 2. Length-changing bounded-impure runs (insG, delinsAT, insG_pos54).
    impure_counts = Counter(site for row in impure for site in row)
    clean_totals = Counter(site for row in clean for site in row)
    for site, (_base, rlen) in meta.items():
        i_tot = impure_counts.get(site, 0)
        b_tot = clean_totals.get(site, 0) + i_tot
        if b_tot < min_r or i_tot < max(min_r, math.ceil(af_min * b_tot)):
            continue
        st, en = site[1], site[1] + rlen
        if st == 0 or en >= len(cons) or near_benign(st):
            continue
        ps = get_projs()
        idxs = [
            i
            for i, row in enumerate(impure)
            if site in row
            and ps[i].covers(st, en)
            and ((ps[i].t2q[en] - ps[i].t2q[st]) - rlen) % 3 != 0
        ]
        if len(idxs) >= max(min_r, math.ceil(af_min * b_tot)):
            ulen = med_carrier_unit_len(st, idxs)
            if ulen != unit_bp and ulen % 3 != 0:
                return True

    # 3. Clean run lengthenings (+1 mod 3) via strand-aware run_minor_sites or peer-excess ratio.
    for entry in run_minor_sites(clean, strands, meta, settings, known, impure=None):
        if (
            entry["observation"] == CLEAN
            and entry["minor"] > entry["major"]
            and (entry["minor"] - entry["major"]) % 3 != 0
        ):
            site = entry["site"]
            if not near_benign(site[1]):
                idxs = [i for i, row in enumerate(clean) if row.get(site) == entry["minor"]]
                ulen = med_carrier_unit_len(site[1], idxs)
                if ulen > unit_bp and ulen % 3 != 0:
                    return True

    clean_counts: dict[Site, Counter[int]] = {site: Counter() for site in meta}
    for row in clean:
        for site, obs_len in row.items():
            clean_counts[site][obs_len] += 1
    clean_peers: dict[tuple[str, int, int], list[float]] = defaultdict(list)
    clean_classes: Counter[tuple[str, int]] = Counter()
    for site, (base, rlen) in meta.items():
        ctot = sum(clean_counts[site].values())
        clean_classes[(base, rlen)] += int(ctot > 0)
        if ctot >= min_r:
            for ol, cnt in clean_counts[site].items():
                if ol != rlen:
                    clean_peers[(base, rlen, ol - rlen)].append(cnt / ctot)
    for site, (base, rlen) in meta.items():
        ctot = sum(clean_counts[site].values())
        if ctot < min_r or near_benign(site[1]):
            continue
        floor = max(min_r, math.ceil(af_min * ctot))
        n_cls = clean_classes[(base, rlen)]
        for ol, cnt in clean_counts[site].items():
            if ol > rlen and (ol - rlen) % 3 != 0 and cnt >= floor:
                rate = cnt / ctot
                bg = max(_loo_peer_median(rate, clean_peers[(base, rlen, ol - rlen)], n_cls), 0.02)
                if rate >= SLIPPAGE_RUN_MINOR_MIN_RATIO * bg:
                    idxs = [i for i, row in enumerate(clean) if row.get(site) == ol]
                    ulen = med_carrier_unit_len(site[1], idxs)
                    if ulen > unit_bp and ulen % 3 != 0:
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
    feats, meta = features(cons, seqs, settings, clean=clean, impure=impure)
    counts = site_counts(feats)
    min_r = settings.phase_min_minor_reads
    af_min = settings.het_af_min

    col_hits = 0
    ins_hit = False
    for (kind, pos), c in counts.items():
        tot = sum(c.values())
        if not tot:
            continue
        small_floor = max(SLIPPAGE_MIN_VERIFY_READS, math.ceil(af_min * tot))
        if kind == "col":
            for base, cnt in c.most_common():
                if base == cons[pos]:
                    continue
                if cnt / tot >= settings.qc_residual_af or (
                    cnt
                    >= (
                        small_floor
                        if tot < SLIPPAGE_SMALL_SHADOW_MAX
                        else max(min_r, math.ceil(af_min * tot))
                    )
                ):
                    col_hits += 1
                break
        elif kind == "ins":
            non_empty = tot - c.get("", 0)
            req = (
                small_floor
                if tot < SLIPPAGE_SMALL_SHADOW_MAX
                else max(min_r, math.ceil(af_min * tot))
            )
            if non_empty >= req:
                ins_hit = True

    known_ev = known if known is not None else KnownEventSites()

    if allow_col_snps and col_hits > 2:
        if len(sampled) < min_r:
            return ShadowHet(col_hits, False)
        hit = _shifted_band_frameshift_hit(
            cons,
            seqs,
            strands,
            feats,
            counts,
            meta,
            clean,
            impure,
            settings,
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
        clean, strands, meta, settings, known_ev, impure=impure
    ):
        return ShadowHet(col_hits, True)
    if _small_or_impure_run_hit(
        cons,
        seqs,
        meta,
        clean,
        impure,
        settings,
        check_clean=len(sampled) < SLIPPAGE_SMALL_SHADOW_MAX,
    ):
        return ShadowHet(col_hits, True)
    return ShadowHet(col_hits, False)
