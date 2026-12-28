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


def shift_profiles(
    feats: list[dict[Site, Any]],
    strands: list[str],
    meta: Meta,
    site: Site,
    length: int,
    settings: HybridSettings,
) -> ShiftProfile:
    """Per-strand length-error profile of runs of the site's base with true ``length``.

    Errors beyond ``phase_run_error_cap`` are capped; each profile adds
    ``hp_background_pseudocount`` per error value, so a strand without peer
    observations is uniform (uninformative) rather than missing.
    """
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
    p_minor = shift_profiles(feats, strands, meta, site, minor, settings)
    p_major = shift_profiles(feats, strands, meta, site, major, settings)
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


def share_lower_bound_weighted(
    buckets: Sequence[tuple[tuple[float, float], int]], alpha: float
) -> float:
    """One-sided lower confidence bound (level 1 - ``alpha``) over weighted unique buckets."""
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
    if not obs:
        return 0.0
    return share_lower_bound_weighted(list(Counter(obs).items()), alpha)
