"""Stutter-aware strand-bias test and read classification at homopolymer-run sites.

A run-length site cannot use the exact Fisher allele x strand test of a column site:
nanopore homopolymer stutter is strand-asymmetric (a C run is read with many more
length errors on one strand than on the other), so a true heterozygous run looks
"depleted" on the noisier strand although both strands carry the two alleles in the
same proportion. Here each observed run length is explained, per strand, by the
length-error profile measured at the *other* runs of the same base in the site table
(leave-one-out; same consensus length first, any length of that base otherwise, as in
``phase_sites._run_background``). The allele weight ``f`` of the minor length in the
two-length mixture is estimated per strand and jointly (``evidence.event_allele_fraction``);
the joint weight must reach ``het_af_min`` (the caller's floor), and a likelihood-ratio test
(one degree of freedom) of "one weight for both strands" against "a weight per strand" gives
the strand-bias p value. A strand-specific systematic error at one site (present on one
strand only) still fails; strand-specific stutter that every run of that base shares is
absorbed by the profiles.

``share_lower_bound`` gives the one-sided profile-likelihood lower confidence bound of
such a mixture weight (the single-event split's peak-level gate).

Every tunable is a validated ``HybridSettings`` field (``phase_run_error_cap``,
``hp_background_pseudocount``); nothing is defaulted from ``DEFAULT_SETTINGS``.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Sequence
from statistics import NormalDist
from typing import Any

from muc_one_span.hybrid.evidence import event_allele_fraction, event_allele_fraction_weighted
from muc_one_span.settings import HybridSettings

Site = tuple[str, int]
Meta = dict[Site, tuple[str, int]]
# strand -> smoothed probability of each length error (observed - true), index + cap.
ShiftProfile = dict[str, list[float]]


class ShiftProfileTable:
    """Precomputed per-strand capped length-error counts for O(1) LOO shift profiles."""

    def __init__(
        self,
        feats: list[dict[Site, Any]],
        strands: list[str],
        meta: Meta,
        settings: HybridSettings,
    ) -> None:
        self.meta = meta
        self.cap = settings.phase_run_error_cap
        self.size = 2 * self.cap + 1
        self.pseudo = settings.hp_background_pseudocount
        self.strands = list(dict.fromkeys(strands))
        strand_idx = {st: i for i, st in enumerate(self.strands)}
        n_strands = len(self.strands)
        cap, size = self.cap, self.size
        run_items = [(p, base, ref_len) for p, (base, ref_len) in meta.items()]
        self._site_err: dict[Site, list[list[int]]] = {
            p: [[0] * size for _ in range(n_strands)] for p, _b, _l in run_items
        }
        self._site_tot: dict[Site, list[int]] = {p: [0] * n_strands for p, _b, _l in run_items}
        for f, strand in zip(feats, strands, strict=True):
            si = strand_idx[strand]
            for p, _base, ref_len in run_items:
                observed = f.get(p)
                if observed is not None:
                    d = observed - ref_len
                    idx = 0 if d <= -cap else (size - 1 if d >= cap else d + cap)
                    self._site_err[p][si][idx] += 1
                    self._site_tot[p][si] += 1
        self._cls_n: dict[tuple[str, int], int] = {}
        self._cls_err: dict[tuple[str, int], list[list[int]]] = {}
        self._cls_tot: dict[tuple[str, int], list[int]] = {}
        self._base_err: dict[str, list[list[int]]] = {}
        self._base_tot: dict[str, list[int]] = {}
        for p, base, ref_len in run_items:
            ckey = (base, ref_len)
            self._cls_n[ckey] = self._cls_n.get(ckey, 0) + 1
            c_err = self._cls_err.get(ckey)
            if c_err is None:
                c_err = [[0] * size for _ in range(n_strands)]
                self._cls_err[ckey] = c_err
                self._cls_tot[ckey] = [0] * n_strands
            c_tot = self._cls_tot[ckey]
            b_err = self._base_err.get(base)
            if b_err is None:
                b_err = [[0] * size for _ in range(n_strands)]
                self._base_err[base] = b_err
                self._base_tot[base] = [0] * n_strands
            b_tot = self._base_tot[base]
            s_err = self._site_err[p]
            s_tot = self._site_tot[p]
            for si in range(n_strands):
                st_t = s_tot[si]
                if st_t:
                    c_tot[si] += st_t
                    b_tot[si] += st_t
                    se = s_err[si]
                    ce = c_err[si]
                    be = b_err[si]
                    for j in range(size):
                        v = se[j]
                        if v:
                            ce[j] += v
                            be[j] += v

    def profiles(self, site: Site, length: int) -> ShiftProfile:
        """Per-strand LOO length-error profile for ``(site, length)`` in O(cap * strands)."""
        base, site_len = self.meta[site]
        ckey = (base, length)
        n_peers = self._cls_n.get(ckey, 0) - (1 if site_len == length else 0)
        if n_peers > 0:
            tot_err = self._cls_err[ckey]
            tot_cnt = self._cls_tot[ckey]
            subtract = site_len == length
        else:
            tot_err = self._base_err[base]
            tot_cnt = self._base_tot[base]
            subtract = True
        s_err = self._site_err[site]
        s_tot = self._site_tot[site]
        size, pseudo = self.size, self.pseudo
        pseudo_mass = pseudo * size
        out: ShiftProfile = {}
        for si, strand in enumerate(self.strands):
            te = tot_err[si]
            if subtract:
                se = s_err[si]
                denom = (tot_cnt[si] - s_tot[si]) + pseudo_mass
                out[strand] = [(te[j] - se[j] + pseudo) / denom for j in range(size)]
            else:
                denom = tot_cnt[si] + pseudo_mass
                out[strand] = [(te[j] + pseudo) / denom for j in range(size)]
        return out


def shift_profiles(
    feats: list[dict[Site, Any]],
    strands: list[str],
    meta: Meta,
    site: Site,
    length: int,
    settings: HybridSettings,
    *,
    table: ShiftProfileTable | None = None,
) -> ShiftProfile:
    """Per-strand length-error profile of runs of the site's base with true ``length``.

    Errors beyond ``phase_run_error_cap`` are capped; each profile adds
    ``hp_background_pseudocount`` per error value, so a strand without peer
    observations is uniform (uninformative) rather than missing.
    """
    if table is not None:
        return table.profiles(site, length)
    base = meta[site][0]
    others = [p for p, (b, _n) in meta.items() if p != site and b == base]
    peers = [p for p in others if meta[p][1] == length] or others
    cap = settings.phase_run_error_cap
    per: dict[str, Counter[int]] = {st: Counter() for st in strands}
    for f, strand in zip(feats, strands, strict=True):
        for p in peers:
            observed = f.get(p)
            if observed is not None:
                per[strand][max(-cap, min(cap, observed - meta[p][1]))] += 1
    size = 2 * cap + 1
    pseudo = settings.hp_background_pseudocount
    out = {}
    for strand, c in per.items():
        tot = sum(c.values())
        out[strand] = [(c.get(i - cap, 0) + pseudo) / (tot + pseudo * size) for i in range(size)]
    return out


def length_prob(profile: ShiftProfile, strand: str, observed: int, true_len: int) -> float:
    """P(observed run length | true length) on ``strand`` from its error profile."""
    p = profile[strand]
    cap = len(p) // 2
    return p[max(-cap, min(cap, observed - true_len)) + cap]


def _loglik_weighted(buckets: Sequence[tuple[tuple[float, float], int]], f: float) -> float:
    total = 0.0
    one_minus_f = 1.0 - f
    for (p1, p0), w in buckets:
        prob = f * p1 + one_minus_f * p0
        if prob <= 0.0:
            return -math.inf
        total += w * math.log(prob)
    return total


def _loglik(obs: list[tuple[float, float]], f: float) -> float:
    return _loglik_weighted(list(Counter(obs).items()), f)


def run_mixture(
    feats: list[dict[Site, Any]],
    strands: list[str],
    meta: Meta,
    site: Site,
    alleles: tuple[int, int],
    settings: HybridSettings,
    *,
    table: ShiftProfileTable | None = None,
) -> tuple[float, float]:
    """(minor-length weight, strand-bias p value) of a run site's two-length mixture.

    ``alleles`` is (major length, minor length). The weight is the maximum-likelihood
    share of the minor length over all reads once each strand's stutter is modelled, so
    a draft run of the wrong length, or stutter that the other runs share, gives a
    weight near 0 however often the stuttered length is observed. The p value tests
    "one weight for both strands" against "a weight per strand" by the likelihood-ratio
    statistic ``2 * (sum_s max log L_s(f_s) - max log L(f))`` against a chi-square
    distribution with one degree of freedom; with reads on one strand only there is
    nothing to compare and the p value is 1.
    """
    major, minor = alleles
    p_minor = shift_profiles(feats, strands, meta, site, minor, settings, table=table)
    p_major = shift_profiles(feats, strands, meta, site, major, settings, table=table)
    obs: dict[str, list[tuple[float, float]]] = {}
    for f, strand in zip(feats, strands, strict=True):
        k = f.get(site)
        if k is not None:
            obs.setdefault(strand, []).append(
                (length_prob(p_minor, strand, k, minor), length_prob(p_major, strand, k, major))
            )
    pooled = [o for v in obs.values() for o in v]
    weight = event_allele_fraction(pooled)
    if len(obs) < 2:
        return weight, 1.0
    split = sum(_loglik(v, event_allele_fraction(v)) for v in obs.values())
    stat = max(0.0, 2 * (split - _loglik(pooled, weight)))
    # Chi-square survival function with one degree of freedom (the extra strand weight).
    return weight, math.erfc(math.sqrt(stat / 2))


def _validate_alpha(alpha: float) -> None:
    if isinstance(alpha, bool) or not math.isfinite(alpha) or not (0.0 < alpha <= 0.5):
        raise ValueError(f"alpha must lie in (0, 0.5], got {alpha!r}")


def share_lower_bound_weighted(
    buckets: Sequence[tuple[tuple[float, float], int]], alpha: float
) -> float:
    """One-sided lower confidence bound (level 1 - ``alpha``) over weighted unique buckets."""
    _validate_alpha(alpha)
    best = event_allele_fraction_weighted(buckets)
    if best <= 0:
        return 0.0
    z = NormalDist().inv_cdf(1 - alpha)
    floor = _loglik_weighted(buckets, best) - z * z / 2
    lo, hi = 0.0, best
    while True:
        mid = (lo + hi) / 2
        if mid <= lo or mid >= hi:
            return hi
        if _loglik_weighted(buckets, mid) < floor:
            lo = mid
        else:
            hi = mid


def share_lower_bound(obs: list[tuple[float, float]], alpha: float) -> float:
    """One-sided lower confidence bound (level 1 - ``alpha``) of a mixture weight.

    ``obs`` are ``(p_minor, p_major)`` per read, as in ``run_mixture`` (a column read
    is ``(1, 0)`` or ``(0, 1)``). The bound is the profile-likelihood limit below the
    maximum-likelihood weight where the log-likelihood has dropped by ``z**2 / 2``
    (``z`` the standard normal ``1 - alpha`` quantile; signed-root likelihood ratio).
    The log-likelihood is concave, so bisection finds it; the loop ends when the float
    interval cannot shrink any further (no tolerance tunable). A weight of 0 gives 0.
    """
    _validate_alpha(alpha)
    if not obs:
        return 0.0
    return share_lower_bound_weighted(list(Counter(obs).items()), alpha)
