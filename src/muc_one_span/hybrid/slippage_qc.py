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
SLIPPAGE_RELAX_ALPHA_MIN_READS = 30
SLIPPAGE_RUN_MINOR_MIN_RATIO = 2.5
SLIPPAGE_RUN_MINOR_STRONG_RATIO = 5.0
SLIPPAGE_RUN_MINOR_ALPHA = 0.05
SLIPPAGE_BINOM_ALPHA = 0.01
SLIPPAGE_SMALL_SHIFTED_BINOM_MAX = 0.0005
_ISOLATED_LONG_RUN_MIN_LEN = 8  # matches run_minor._CANONICAL_EXTRAP_MAX_LEN
_UNIT_PAD_BP = 5
_UNIT_TAIL_EXCLUDE_BP = 10
_UNIT_TAIL_MIN_LEN_BP = 30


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


def _binom_upper_tail(k: int, n: int, p: float) -> float:
    """Exact one-sided P(Binomial(n, p) >= k), overflow-safe for any ``n``."""
    if k <= 0 or p >= 1.0:
        return 1.0
    if k > n or p <= 0.0:
        return 0.0
    log_p, log_q = math.log(p), math.log1p(-p)
    log_n = math.lgamma(n + 1)
    return min(
        1.0,
        sum(
            math.exp(
                log_n - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * log_p + (n - i) * log_q
            )
            for i in range(k, n + 1)
        ),
    )


def _pooled_loo_bg(
    base: str,
    ref_len: int,
    obs_key: Any,
    cnt: int,
    tot: int,
    cls_runs: Counter[tuple[str, int]],
    cls_tot: Counter[tuple[str, int]],
    cls_obs: Counter[tuple[str, int, Any]],
    base_tot: Counter[str],
    base_obs: Counter[tuple[str, Any]],
) -> float:
    """Smoothed pooled leave-one-out peer rate with nearest-length same-base fallback."""
    if cls_runs[(base, ref_len)] >= 2:
        p_cnt = cls_obs[(base, ref_len, obs_key)] - cnt
        p_tot = cls_tot[(base, ref_len)] - tot
    else:
        peer_lens = [ln for (b, ln), n_runs in cls_runs.items() if b == base and n_runs >= 2]
        if peer_lens:
            near_len = min(peer_lens, key=lambda ln: (abs(ln - ref_len), -ln))
            p_cnt = cls_obs[(base, near_len, obs_key)]
            p_tot = cls_tot[(base, near_len)]
        else:
            p_cnt = base_obs[(base, obs_key)] - cnt
            p_tot = base_tot[base] - tot
    return (p_cnt + 0.5) / (p_tot + 1.0) if p_tot > 0 else 0.0


def _run_span_bounds(
    proj: Columns,
    st: int,
    en: int,
    left_run_base: str | None = None,
    right_run_base: str | None = None,
) -> tuple[int, int]:
    """Read slice ``(left, right)`` spanning consensus run ``[st, en)``, excluding adjacent-run stutter."""
    left = proj.t2q[st - 1] + 1 if st > 0 else proj.t2q[st]
    if left_run_base and st > 0:
        ins_st = proj.ins.get(st, "")
        left += len(ins_st) - len(ins_st.lstrip(left_run_base))
    right = proj.t2q[en]
    if right_run_base:
        ins_en = proj.ins.get(en, "")
        right -= len(ins_en) - len(ins_en.rstrip(right_run_base))
    return left, max(left, right)


def _run_span_len(
    proj: Columns,
    st: int,
    en: int,
    left_run_base: str | None = None,
    right_run_base: str | None = None,
) -> int:
    """Read bases spanning consensus run ``[st, en)``, excluding adjacent-run boundary stutter."""
    left, right = _run_span_bounds(proj, st, en, left_run_base, right_run_base)
    return right - left


def _clean_run_excess(
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    wide_only_above: int | None = None,
    binom_cutoff: float | None = None,
) -> list[tuple[Site, int, int, float, float]]:
    """Return ``(site, ref_len, obs_len, rate, bg)`` for clean minors exceeding pooled LOO peers."""
    clean_counts: dict[Site, Counter[int]] = {site: Counter() for site in meta}
    for row in clean:
        for site, obs_len in row.items():
            clean_counts[site][obs_len] += 1

    bg_win = settings.phase_run_bg_window
    cls_runs: Counter[tuple[str, int]] = Counter()
    cls_tot: Counter[tuple[str, int]] = Counter()
    cls_obs: Counter[tuple[str, int, Any]] = Counter()
    base_tot: Counter[str] = Counter()
    base_obs: Counter[tuple[str, Any]] = Counter()
    for site, (base, ref_len) in meta.items():
        c_tot = sum(clean_counts[site].values())
        if c_tot <= 0:
            continue
        cls_runs[(base, ref_len)] += 1
        cls_tot[(base, ref_len)] += c_tot
        base_tot[base] += c_tot
        for obs_len, cnt in clean_counts[site].items():
            delta = obs_len - ref_len
            if delta == 0:
                continue
            key: Any = ("wide", 1 if delta > 0 else -1) if abs(delta) > bg_win else delta
            cls_obs[(base, ref_len, key)] += cnt
            base_obs[(base, key)] += cnt

    af_min = settings.het_af_min
    bonf = SLIPPAGE_BINOM_ALPHA / max(1, len(meta)) if binom_cutoff is None else binom_cutoff
    wide_only = wide_only_above is not None and len(clean) >= wide_only_above
    hits: list[tuple[Site, int, int, float, float]] = []
    for site, (base, ref_len) in meta.items():
        c_tot = sum(clean_counts[site].values())
        if c_tot < SLIPPAGE_MIN_VERIFY_READS:
            continue
        floor = _minor_floor(c_tot, settings)
        wide_floor = min(floor, settings.phase_min_minor_reads)
        n_cls = cls_runs[(base, ref_len)]
        wide_by_sign: dict[int, list[tuple[int, int]]] = {1: [], -1: []}
        for obs_len, cnt in clean_counts[site].items():
            delta = obs_len - ref_len
            if delta == 0:
                continue
            if abs(delta) > bg_win:
                wide_by_sign[1 if delta > 0 else -1].append((obs_len, cnt))
                continue
            if wide_only or cnt < floor:
                continue
            if n_cls < 2 and ref_len > _ISOLATED_LONG_RUN_MIN_LEN and delta < 0:
                continue
            rate = cnt / c_tot
            bg = _pooled_loo_bg(
                base, ref_len, delta, cnt, c_tot, cls_runs, cls_tot, cls_obs, base_tot, base_obs
            )
            if (
                rate >= max(SLIPPAGE_RUN_MINOR_MIN_RATIO * bg, af_min)
                and _binom_upper_tail(cnt, c_tot, bg) <= bonf
            ):
                hits.append((site, ref_len, obs_len, rate, bg))
        for sign, items in wide_by_sign.items():
            if not items or (n_cls < 2 and ref_len > _ISOLATED_LONG_RUN_MIN_LEN and sign < 0):
                continue
            cnt = sum(c for _, c in items)
            if cnt < wide_floor:
                continue
            rate = cnt / c_tot
            bg = _pooled_loo_bg(
                base,
                ref_len,
                ("wide", sign),
                cnt,
                c_tot,
                cls_runs,
                cls_tot,
                cls_obs,
                base_tot,
                base_obs,
            )
            if (
                rate >= SLIPPAGE_RUN_MINOR_MIN_RATIO * bg
                and _binom_upper_tail(cnt, c_tot, bg) <= bonf
            ):
                modal_obs = max(items, key=lambda kv: (kv[1], -abs(kv[0] - ref_len)))[0]
                hits.append((site, ref_len, modal_obs, rate, bg))
    return hits


def _impure_run_excess(
    cons_len: int,
    seqs: Sequence[str],
    projs: Sequence[Columns],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    impure: list[dict[Site, int]],
    settings: HybridSettings,
    *,
    positive_only: bool = False,
    binom_cutoff: float | None = None,
) -> list[tuple[Site, list[int]]]:
    """Return ``(site, idxs)`` for signature-grouped impure frameshifts exceeding pooled LOO peers."""
    clean_totals = Counter(site for row in clean for site in row)
    raw_impure_counts = Counter(site for row in impure for site in row)
    run_before = {st: b for (_k, st), (b, _rl) in meta.items()}
    run_after = {st + rl: b for (_k, st), (b, rl) in meta.items()}

    # Group bounded-impure frameshifts by (sign, non_run_bases) so real within-run mutations
    # (insG -> (+1, "G"), delinsAT -> (+1, "AT")) stay together while random errors stay split.
    site_groups: dict[Site, dict[tuple[int, str], list[int]]] = {}
    cls_runs: Counter[tuple[str, int]] = Counter()
    cls_tot: Counter[tuple[str, int]] = Counter()
    cls_obs: Counter[tuple[str, int, Any]] = Counter()
    base_tot: Counter[str] = Counter()
    base_obs: Counter[tuple[str, Any]] = Counter()
    for site, (base, ref_len) in meta.items():
        b_tot = clean_totals.get(site, 0) + raw_impure_counts.get(site, 0)
        if b_tot <= 0:
            continue
        cls_runs[(base, ref_len)] += 1
        cls_tot[(base, ref_len)] += b_tot
        base_tot[base] += b_tot
        st, en = site[1], site[1] + ref_len
        if raw_impure_counts.get(site, 0) == 0 or st == 0 or en >= cons_len:
            continue
        left_b = run_after.get(st)
        right_b = run_before.get(en)
        groups: dict[tuple[int, str], list[int]] = defaultdict(list)
        for i, row in enumerate(impure):
            if site not in row or not projs[i].covers(st, en):
                continue
            left, right = _run_span_bounds(projs[i], st, en, left_b, right_b)
            span = right - left
            if (span - ref_len) % 3 == 0:
                continue
            non_run = "".join(ch for ch in seqs[i][left:right] if ch != base)
            if not non_run:
                continue
            sig = (1 if span > ref_len else -1, non_run)
            groups[sig].append(i)
        if groups:
            site_groups[site] = groups
            for sig, idxs in groups.items():
                cls_obs[(base, ref_len, sig)] += len(idxs)
                base_obs[(base, sig)] += len(idxs)

    af_min = settings.het_af_min
    bonf = SLIPPAGE_BINOM_ALPHA / max(1, len(meta)) if binom_cutoff is None else binom_cutoff
    hits: list[tuple[Site, list[int]]] = []
    for site, groups in site_groups.items():
        base, ref_len = meta[site]
        b_tot = clean_totals.get(site, 0) + raw_impure_counts.get(site, 0)
        if b_tot < SLIPPAGE_MIN_VERIFY_READS:
            continue
        floor = _minor_floor(b_tot, settings)
        for sig, idxs in groups.items():
            if positive_only and sig[0] <= 0:
                continue
            cnt = len(idxs)
            if cnt < floor:
                continue
            rate = cnt / b_tot
            bg = _pooled_loo_bg(
                base, ref_len, sig, cnt, b_tot, cls_runs, cls_tot, cls_obs, base_tot, base_obs
            )
            if (
                rate >= max(SLIPPAGE_RUN_MINOR_MIN_RATIO * bg, af_min)
                and _binom_upper_tail(cnt, b_tot, bg) <= bonf
            ):
                hits.append((site, idxs))
    return hits


def _small_or_impure_run_hit(
    cons_len: int,
    seqs: Sequence[str],
    projs: Sequence[Columns],
    meta: dict[Site, tuple[str, int]],
    clean: list[dict[Site, int]],
    impure: list[dict[Site, int]],
    settings: HybridSettings,
) -> bool:
    """Pooled-LOO binomial check for clean run excess and signature-grouped impure frameshifts."""
    if _clean_run_excess(meta, clean, settings, wide_only_above=SLIPPAGE_RELAX_ALPHA_MIN_READS):
        return True
    return bool(_impure_run_excess(cons_len, seqs, projs, meta, clean, impure, settings))


def _shifted_band_frameshift_hit(
    cons: str,
    seqs: Sequence[str],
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

    def med_carrier_unit_delta(pos: int, idxs: Sequence[int], *, exclude_tail: bool = False) -> int:
        u_idx = max(0, min(len(bounds) - 2, bisect_right(bounds, pos) - 1))
        u_lo, u_hi = bounds[u_idx], bounds[u_idx + 1]
        if (
            exclude_tail
            and u_hi - u_lo >= _UNIT_TAIL_MIN_LEN_BP
            and pos < u_hi - _UNIT_TAIL_EXCLUDE_BP
        ):
            u_hi -= _UNIT_TAIL_EXCLUDE_BP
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
        c_med = statistics.median(c_spans)
        if not exclude_tail and u_hi - u_lo < unit_bp and round(c_med) == unit_bp:
            return 0
        ref_med = statistics.median(nc_spans) if nc_spans else float(u_hi - u_lo)
        return round(c_med - ref_med)

    def near_benign(pos: int) -> bool:
        if not benign_repeats:
            return False
        rep = max(1, bisect_right(bounds, pos))
        return any(abs(rep - bi) <= 1 for bi in benign_repeats)

    # 1. Insertion slots (dupA, ins16bp, ins25bp, insA_pos54) and multi-base deletions (delGCCCA, del18_31).
    c_long_p1 = c_long_tot = 0
    for site, (base, ref_len) in meta.items():
        if base == "C" and ref_len >= 6:
            for row in clean:
                obs = row.get(site)
                if obs is not None:
                    c_long_tot += 1
                    c_long_p1 += int(obs == ref_len + 1)
    tail_p1_bg = (c_long_p1 + 0.5) / (c_long_tot + 1.0) if c_long_tot > 0 else 0.0
    bonf_tail = SLIPPAGE_BINOM_ALPHA / max(1, len(bounds) - 1)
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
            non_empty = [(v, n) for v, n in c.items() if v]
            top_val, top_cnt = max(non_empty, key=lambda kv: kv[1])
            if max(len(v) for v, _ in non_empty) == 1:
                if top_cnt < floor:
                    continue
                idxs = [i for i, row in enumerate(feats) if row.get(("ins", pos), "") == top_val]
            else:
                idxs = [i for i, row in enumerate(feats) if row.get(("ins", pos), "") != ""]
            delta = med_carrier_unit_delta(pos, idxs)
            if delta > 0 and delta % 3 != 0 and not near_benign(pos):
                u_idx = max(0, min(len(bounds) - 2, bisect_right(bounds, pos) - 1))
                at_tail = pos <= bounds[u_idx] + 1 or pos >= bounds[u_idx + 1] - 2
                if (
                    at_tail
                    and top_val.strip("C") == ""
                    and delta <= 3
                    and tail_p1_bg > 0.0
                    and _binom_upper_tail(len(idxs), tot, tail_p1_bg) > bonf_tail
                ):
                    continue
                return True
        elif kind == "col" and pos in del_cols:
            idxs = [i for i, row in enumerate(feats) if row.get(("col", pos)) == "-"]
            delta = med_carrier_unit_delta(pos, idxs, exclude_tail=True)
            if (
                delta <= -2
                and delta % 3 != 0
                and (delta <= -4 or (pos - 1) in del_cols or (pos + 1) in del_cols)
                and not near_benign(pos)
            ):
                return True

    band_floor = _minor_floor(len(clean), settings)
    shifted_bonf = (
        max(SLIPPAGE_BINOM_ALPHA / max(1, len(meta)), SLIPPAGE_SMALL_SHIFTED_BINOM_MAX)
        if len(clean) < SLIPPAGE_SMALL_SHADOW_MAX
        else None
    )

    # 2. Length-changing bounded-impure runs (insG, delinsAT, insG_pos54), signature-grouped & peer-checked.
    for site, idxs in _impure_run_excess(
        len(cons),
        seqs,
        projs,
        meta,
        clean,
        impure,
        settings,
        positive_only=True,
        binom_cutoff=shifted_bonf,
    ):
        if len(idxs) >= band_floor and not near_benign(site[1]):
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

    wide_band_floor = min(band_floor, settings.phase_min_minor_reads)
    for site, ref_len, obs_len, rate, bg in _clean_run_excess(
        meta, clean, settings, binom_cutoff=shifted_bonf
    ):
        if obs_len <= ref_len or (obs_len - ref_len) % 3 == 0 or near_benign(site[1]):
            continue
        is_wide = obs_len - ref_len > settings.phase_run_bg_window
        idxs = [
            i
            for i, row in enumerate(clean)
            if (obs := row.get(site)) is not None
            and (obs - ref_len > settings.phase_run_bg_window if is_wide else obs == obs_len)
        ]
        if len(idxs) < (wide_band_floor if is_wide else band_floor):
            continue
        if len(clean) >= SLIPPAGE_RELAX_ALPHA_MIN_READS and not is_wide:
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

    gap_af_min = settings.phase_gap_af_factor * settings.het_af_min
    gap_cols = {
        pos
        for (kind, pos), c in counts.items()
        if kind == "col"
        and (tot := sum(c.values())) > 0
        and c.get("-", 0) >= _minor_floor(tot, settings)
    }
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
                if base == "-" and (pos - 1) not in gap_cols and (pos + 1) not in gap_cols:
                    if cnt >= req and cnt / tot >= gap_af_min:
                        col_hits += 1
                elif cnt / tot >= settings.qc_residual_af or cnt >= req:
                    col_hits += 1
                break
        elif kind == "ins" and tot - c.get("", 0) >= req:
            non_empty = [(v, n) for v, n in c.items() if v]
            if max(len(v) for v, _ in non_empty) > 1 or max(n for _, n in non_empty) >= req:
                ins_hit = True

    known_ev = known if known is not None else KnownEventSites()
    # Relax alpha to 0.05 only at >=30 reads; Bonferroni-correct below 30 to avoid small-shadow FPs.
    if len(sampled) < SLIPPAGE_RELAX_ALPHA_MIN_READS:
        shadow_settings = replace(
            settings,
            phase_run_minor_alpha=settings.phase_run_minor_alpha / max(1, len(meta)),
        )
    elif settings.phase_run_minor_alpha >= SLIPPAGE_RUN_MINOR_ALPHA:
        shadow_settings = settings
    else:
        shadow_settings = replace(settings, phase_run_minor_alpha=SLIPPAGE_RUN_MINOR_ALPHA)

    if allow_col_snps and col_hits > 2:
        if len(sampled) < SLIPPAGE_MIN_VERIFY_READS:
            return ShadowHet(col_hits, False)
        hit = _shifted_band_frameshift_hit(
            cons,
            seqs,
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
    if _small_or_impure_run_hit(len(cons), seqs, projs, meta, clean, impure, settings):
        return ShadowHet(col_hits, True)
    return ShadowHet(col_hits, False)
