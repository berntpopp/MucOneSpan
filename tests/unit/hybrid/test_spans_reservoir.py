"""Unit tests for spans.py: flank slicing, fast-paths, parallelism, and binned reservoir."""

from __future__ import annotations

import random
from dataclasses import replace
from unittest.mock import patch

import edlib
import pytest

from muc_one_span.hybrid.align import infix_hit, rc
from muc_one_span.hybrid.spans import (
    Anchors,
    ReadCategories,
    ReadRecord,
    SpanRead,
    _mean_q,
    categorize_reads,
)
from muc_one_span.settings import HybridSettings
from tests.unit.hybrid import synth
from tests.unit.hybrid.synth import LAYOUT

S = HybridSettings()
ANCH = Anchors.from_dictionary(synth.RD, S, LAYOUT)


def _baseline_span_in_anchors(
    target: str, anchors: Anchors, settings: HybridSettings
) -> tuple[tuple[int, int, int, str] | None, bool, bool]:
    k = settings.anchor_max_edits
    left = infix_hit(anchors.left, target, k)
    right = None
    if left is not None:
        tail = infix_hit(anchors.right, target[left[1] :], k)
        right = None if tail is None else (tail[0] + left[1], tail[1] + left[1], tail[2])
    if left is not None and right is not None:
        return (left[0], right[1], left[2] + right[2], "motif"), True, True
    kf = max(settings.flank_anchor_edit_floor, k // settings.flank_anchor_edit_divisor)
    lf = infix_hit(anchors.left_flank, target, kf)
    rf = infix_hit(anchors.right_flank, target[lf[1] :], kf) if lf else None
    if lf is None or rf is None:
        return None, left is not None, False
    return (lf[1], rf[0] + lf[1], lf[2] + rf[2], "flank"), left is not None, False


def _baseline_categorize(
    reads: list[ReadRecord], anchors: Anchors, settings: HybridSettings
) -> list[tuple[str, object]]:
    """Un-fast-pathed reference implementation for equivalence verification."""
    k = settings.anchor_max_edits
    lo = settings.min_span_units * anchors.unit_bp
    hi = settings.max_span_units * anchors.unit_bp
    out: list[tuple[str, object]] = []
    for rec in reads:
        seq = rec.seq.upper()
        rev = rc(seq)
        best = None
        has_left = False
        has_right = False
        for strand, target, qual in (("+", seq, rec.qual), ("-", rev, rec.qual[::-1])):
            hit, seen_left, seen_right = _baseline_span_in_anchors(target, anchors, settings)
            has_left = has_left or seen_left
            has_right = has_right or seen_right
            if hit and (best is None or hit[2] < best[0][2]):
                best = (hit, strand, target, qual)
        if best is not None:
            (start, end, edits, basis), strand, target, qual = best
            if lo <= end - start <= hi:
                out.append(
                    (
                        "spanning",
                        (
                            rec.name,
                            target[start:end],
                            _mean_q(qual[start:end]),
                            strand,
                            edits,
                            basis,
                        ),
                    )
                )
                continue
        if not has_right:
            has_right = any(infix_hit(anchors.right, t, k) for t in (seq, rev))
        if has_left and not has_right:
            out.append(("left_anchored", rec))
        elif has_right and not has_left:
            out.append(("right_anchored", rec))
        else:
            out.append(("internal_or_offtarget", rec))
    return out


def test_positional_contracts_and_read_categories_counts() -> None:
    rec = ReadRecord("r1", "ACGT", "IIII")
    assert rec.is_duplex is False and rec.mean_qs is None

    sp = SpanRead("s1", "ACGT", 30.0, "+", 0, "motif")
    assert (sp.left_flank, sp.right_flank, sp.left_flank_qual, sp.right_flank_qual) == (
        "",
        "",
        "",
        "",
    )
    assert (sp.is_duplex, sp.primer_guard_bp, sp.raw_left_flank_len) == (False, 25, 0)

    fallback = ReadCategories(spanning=[sp], left_anchored=[rec])
    assert fallback.counts() == {
        "spanning": 1,
        "left_anchored": 1,
        "right_anchored": 0,
        "internal_or_offtarget": 0,
    }

    capped = ReadCategories(
        spanning=[sp],
        raw_spanning_total=500,
        raw_left_anchored_total=120,
        raw_right_anchored_total=80,
        raw_internal_total=45,
        reservoir_downsampled=True,
    )
    assert capped.counts() == {
        "spanning": 500,
        "left_anchored": 120,
        "right_anchored": 80,
        "internal_or_offtarget": 45,
    }


@pytest.mark.parametrize("strand", ["+", "-"])
def test_amplicon_primer_guard_masks_rs4072037_inside_primer_zone(strand: str) -> None:
    vntr = synth.allele(["X"] * 25)
    left_flank = synth.RD.flanking_left[-45:]
    right_flank = synth.RD.flanking_right[:45]
    fwd_seq = left_flank + vntr + right_flank
    fwd_qual = "".join(chr(33 + ((i % 35) + 5)) for i in range(len(fwd_seq)))
    rec = ReadRecord(
        "amp45",
        fwd_seq if strand == "+" else rc(fwd_seq),
        fwd_qual if strand == "+" else fwd_qual[::-1],
        is_duplex=True,
    )
    cats = categorize_reads([rec], ANCH, S, assay="amplicon")
    (sp,) = cats.spanning
    assert sp.strand == strand
    assert sp.is_duplex is True
    assert sp.primer_guard_bp == 25
    assert sp.raw_left_flank_len == 45
    assert len(sp.left_flank) == 20
    assert sp.left_flank == left_flank[25:]
    assert sp.left_flank_qual == fwd_qual[25:45]
    assert len(sp.right_flank) == 20
    assert sp.right_flank == right_flank[:20]
    assert sp.right_flank_qual == fwd_qual[45 + len(vntr) : 45 + len(vntr) + 20]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_amplicon_and_genomic_preserve_rs4072037_outside_primer_guard(strand: str) -> None:
    vntr = synth.allele(["X"] * 25)
    # 90 bp flanks with rs4072037 (-37 bp from VNTR start) mutated from G -> A.
    left_list = list(synth.RD.flanking_left[-90:])
    assert left_list[-37] == "G"
    left_list[-37] = "A"
    left_flank = "".join(left_list)
    right_flank = synth.RD.flanking_right[:90]
    fwd_seq = left_flank + vntr + right_flank
    fwd_qual = "I" * len(fwd_seq)
    rec = ReadRecord(
        "long90",
        fwd_seq if strand == "+" else rc(fwd_seq),
        fwd_qual,
    )
    amp = categorize_reads([rec], ANCH, S, assay="amplicon").spanning[0]
    assert amp.raw_left_flank_len == 90
    assert amp.primer_guard_bp == 25
    assert len(amp.left_flank) == 65  # 90 - 25 primer guard (< flank_slice_bp=80)
    assert amp.left_flank[-37] == "A"
    assert len(amp.right_flank) == 65

    gen = categorize_reads([rec], ANCH, S, assay="genomic").spanning[0]
    assert gen.raw_left_flank_len == 90
    assert gen.primer_guard_bp == 0
    assert len(gen.left_flank) == 80
    assert gen.left_flank == left_flank[-80:]
    assert gen.left_flank[-37] == "A"
    assert len(gen.right_flank) == 80
    assert gen.right_flank == right_flank[:80]


def test_flank_slice_short_flank_and_flank_fallback_basis() -> None:
    vntr = synth.allele(["X"] * 25)
    broken = vntr[:5] + "T" * 40 + vntr[45:]
    # Mutated motif 1 -> falls back to flank anchors; 45 bp flanks keep 20 bp after 25 bp guard.
    read_seq = synth.RD.flanking_left[-45:] + broken + synth.RD.flanking_right[:45]
    cats = categorize_reads(
        [ReadRecord("flank_fb", read_seq, "I" * len(read_seq))],
        ANCH,
        replace(S, anchor_max_edits=6),
        assay="amplicon",
    )
    (sp,) = cats.spanning
    assert sp.anchor_basis == "flank"
    assert sp.raw_left_flank_len == 45
    assert len(sp.left_flank) == 20
    assert len(sp.right_flank) == 20

    short_seq = synth.RD.flanking_left[-15:] + vntr + synth.RD.flanking_right[:15]
    short_sp = categorize_reads(
        [ReadRecord("short15", short_seq, "I" * len(short_seq))],
        ANCH,
        S,
        assay="amplicon",
    ).spanning[0]
    assert short_sp.raw_left_flank_len == 15
    assert short_sp.left_flank == ""
    assert short_sp.right_flank == ""


def test_categorize_reads_validates_assay_and_threads() -> None:
    with pytest.raises(ValueError, match="assay"):
        categorize_reads([], ANCH, S, assay="wgs")
    with pytest.raises(ValueError, match="threads"):
        categorize_reads([], ANCH, S, threads=0)


def test_fast_path_reduces_edlib_calls_and_matches_reference() -> None:
    vntr_a = synth.allele(["X"] * 25)
    vntr_b = synth.allele(["X"] * 35)
    rng = random.Random(123)
    adversarial: list[ReadRecord] = []
    # Mix clean, noisy (HiFi/ONT), flank-fallback, dimers, fragments, and random junk.
    adversarial.extend(synth.reads(vntr_a, 80, err=0.0, seed=1))
    adversarial.extend(synth.reads(vntr_a, 80, err=0.02, seed=2))
    adversarial.extend(synth.reads(vntr_b, 60, err=0.015, seed=3))
    adversarial.extend(synth.concatemers(vntr_a, vntr_b, 10, err=0.01, seed=4))
    broken = vntr_a[:5] + "T" * 40 + vntr_a[45:]
    adversarial.append(
        ReadRecord(
            "flank_mut",
            synth.RD.flanking_left[-40:] + broken + synth.RD.flanking_right[:40],
            "5" * (80 + len(broken)),
        )
    )
    adversarial.append(
        ReadRecord(
            "left_frag",
            synth.RD.flanking_left[-40:] + synth.RD.repeats["1"],
            "5" * 100,
        )
    )
    adversarial.append(
        ReadRecord(
            "right_frag",
            rc(synth.RD.repeats["9"] + synth.RD.flanking_right[:40]),
            "5" * 100,
        )
    )
    adversarial.append(
        ReadRecord(
            "too_short_span",
            synth.RD.repeats["1"] + synth.RD.repeats["X"] * 5 + synth.RD.repeats["9"],
            "5" * 420,
        )
    )
    for i in range(20):
        junk = "".join(rng.choice("ACGT") for _ in range(1500))
        adversarial.append(ReadRecord(f"junk_{i}", junk, "5" * 1500))

    baseline = _baseline_categorize(adversarial, ANCH, S)
    cats = categorize_reads(adversarial, ANCH, S)
    got_span = [
        (sp.name, sp.seq, sp.mean_q, sp.strand, sp.anchor_edits, sp.anchor_basis)
        for sp in cats.spanning
    ]
    exp_span = sorted(payload for kind, payload in baseline if kind == "spanning")
    assert sorted(got_span) == exp_span
    assert sorted(cats.left_anchored, key=lambda r: r.name) == sorted(
        (payload for kind, payload in baseline if kind == "left_anchored"),
        key=lambda r: r.name,  # type: ignore[union-attr]
    )
    assert sorted(cats.right_anchored, key=lambda r: r.name) == sorted(
        (payload for kind, payload in baseline if kind == "right_anchored"),
        key=lambda r: r.name,  # type: ignore[union-attr]
    )
    assert sorted(cats.internal_or_offtarget, key=lambda r: r.name) == sorted(
        (payload for kind, payload in baseline if kind == "internal_or_offtarget"),
        key=lambda r: r.name,  # type: ignore[union-attr]
    )

    # Measure edlib.align call reduction on clean/typical noisy reads (200 reads).
    typical = synth.reads(vntr_a, 100, err=0.0, seed=10) + synth.reads(
        vntr_a, 100, err=0.02, seed=11
    )
    real_align = edlib.align

    def _count_edlib(fn: object) -> int:
        count = 0

        def wrapped(*args: object, **kwargs: object) -> object:
            nonlocal count
            count += 1
            return real_align(*args, **kwargs)

        with patch("muc_one_span.hybrid.align.edlib.align", side_effect=wrapped):
            fn(typical, ANCH, S)  # type: ignore[operator]
        return count

    calls_fast = _count_edlib(categorize_reads)
    calls_base = _count_edlib(_baseline_categorize)
    assert calls_fast <= 0.5 * calls_base


def test_multithreaded_matches_single_threaded_across_batches() -> None:
    vntr_a = synth.allele(["X"] * 25)
    vntr_b = synth.allele(["X"] * 35)
    records = (
        synth.reads(vntr_a, 1400, err=0.01, seed=21)
        + synth.reads(vntr_b, 900, err=0.01, seed=22)
        + [ReadRecord(f"l_{i}", vntr_a[:700], "5" * 700) for i in range(150)]
        + [ReadRecord(f"r_{i}", vntr_a[-700:], "5" * 700) for i in range(150)]
        + [ReadRecord(f"j_{i}", "ACGT" * 200, "5" * 800) for i in range(150)]
    )
    single = categorize_reads((r for r in records), ANCH, S, assay="genomic", threads=1)
    multi = categorize_reads((r for r in records), ANCH, S, assay="genomic", threads=4)
    assert single == multi
    assert single.counts() == {
        "spanning": 2300,
        "left_anchored": 150,
        "right_anchored": 150,
        "internal_or_offtarget": 150,
    }
    assert single.reservoir_downsampled is False


def test_order_invariant_binned_reservoir_preserves_proportions_and_raw_counts() -> None:
    vntr_a = synth.allele(["X"] * 25)  # 34u
    vntr_b = synth.allele(["X"] * 35)  # 44u
    vntr_c = synth.allele(["X"] * 18)  # 27u (minor 5% bin)
    reads = (
        synth.reads(vntr_a, 800, err=0.0, seed=31)
        + synth.reads(vntr_b, 150, err=0.0, seed=32)
        + synth.reads(vntr_c, 50, err=0.0, seed=33)
        + [ReadRecord(f"left_{i}", vntr_a[:700], "5" * 700) for i in range(250)]
        + [ReadRecord(f"right_{i}", vntr_a[-700:], "5" * 700) for i in range(250)]
        + [ReadRecord(f"junk_{i}", "ACGT" * 200, "5" * 800) for i in range(250)]
    )
    capped_settings = replace(S, max_spanning_reads_cap=100)
    baseline = categorize_reads(reads, ANCH, capped_settings, threads=1)

    assert baseline.reservoir_downsampled is True
    assert len(baseline.spanning) == 100
    assert baseline.counts() == {
        "spanning": 1000,
        "left_anchored": 250,
        "right_anchored": 250,
        "internal_or_offtarget": 250,
    }
    # cap_other = min(cap=100, 2000) = 100 for non-spanning categories
    assert len(baseline.left_anchored) == 100
    assert len(baseline.right_anchored) == 100
    assert len(baseline.internal_or_offtarget) == 100
    assert baseline.raw_bin_counts == {27: 50, 34: 800, 44: 150}

    # Exact Hamilton proportional split: 80 @ 34u, 15 @ 44u, 5 @ 27u.
    kept_bins: dict[int, int] = {}
    for sp in baseline.spanning:
        b = round(sp.length / ANCH.unit_bp)
        kept_bins[b] = kept_bins.get(b, 0) + 1
    assert kept_bins == {27: 5, 34: 80, 44: 15}

    # 3-seed random FASTQ shuffle produces IDENTICAL ReadCategories (and matches threads=4).
    for perm_seed in (1, 7, 42):
        shuffled = list(reads)
        random.Random(perm_seed).shuffle(shuffled)
        got_t1 = categorize_reads(shuffled, ANCH, capped_settings, threads=1)
        got_t4 = categorize_reads(shuffled, ANCH, capped_settings, threads=4)
        assert got_t1 == baseline
        assert got_t4 == baseline


def test_reservoir_handles_identical_duplicate_reads_and_non_spanning_2000_cap() -> None:
    vntr = synth.allele(["X"] * 25)
    dup = ReadRecord(
        "dup",
        synth.RD.flanking_left[-30:] + vntr + synth.RD.flanking_right[:30],
        "5" * (60 + len(vntr)),
    )
    other = [ReadRecord(f"j_{i}", "ACGT" * 200, "5" * 800) for i in range(2100)]
    cats = categorize_reads(
        [dup] * 300 + other,
        ANCH,
        replace(S, max_spanning_reads_cap=5000),
        threads=2,
    )
    assert len(cats.spanning) == 300
    assert cats.reservoir_downsampled is False
    assert cats.counts()["internal_or_offtarget"] == 2100
    assert len(cats.internal_or_offtarget) == 2000

    cats_capped = categorize_reads(
        [dup] * 300,
        ANCH,
        replace(S, max_spanning_reads_cap=50),
    )
    assert len(cats_capped.spanning) == 50
    assert cats_capped.counts()["spanning"] == 300
    assert cats_capped.reservoir_downsampled is True


def test_cigar_run_obs_matches_extract_run_obs_across_edge_cases() -> None:
    from muc_one_span.hybrid.align import cigar_run_obs, global_columns
    from muc_one_span.hybrid.polish import _runs, extract_run_obs

    cons = "CCCCAAAGGGTTTTACGTCCCCC"
    n_cons = len(cons)
    run_fast = [
        (("run", s), s, e, b, cons[s - 1] if s > 0 else None, cons[e] if e < n_cons else None)
        for s, e, b in _runs(cons, 3)
    ]
    reads = [
        cons,
        "",
        "CC" + cons,  # leading insertion before s=0
        cons + "CC",  # trailing insertion after e=len(cons)
        "CCCAAAGGGTTTTACGTCCCC",  # shortened start/end boundary runs
        "CCCCAAAGGGTTTACGTCCCCCC",  # clean T4->T3 and trailing C5->C6
        "CCCCAAAGGATTTACGTCCCCCC",  # impure G3->GGA and T4->T3
        "CCCCAAAGGGGTTTTACGTCCCCC",  # adjacent A3->A3 / G3->G4 boundary
        "CCCCACGTTTTACGTCCCCC",  # deleted A3 + G3
        "ACGT",
    ]
    for read in reads:
        proj = global_columns(read, cons)
        ref_c, ref_i = extract_run_obs(read, proj, run_fast, None, True, True)
        got_c, got_i = cigar_run_obs(read, cons, run_fast, want_impure=True)
        assert got_c == ref_c and got_i == ref_i
        got_c_only, got_i_empty = cigar_run_obs(read, cons, run_fast, want_impure=False)
        assert got_c_only == ref_c and got_i_empty == {}

    # Single-homopolymer consensus with trailing insertion.
    mono = "CCCCCCC"
    mono_runs = [(("run", 0), 0, 7, "C", None, None)]
    for read in (mono, "CC" + mono + "CC", "CCCCC", "CCCACCC", ""):
        proj = global_columns(read, mono)
        ref_c, ref_i = extract_run_obs(read, proj, mono_runs, None, True, True)
        got_c, got_i = cigar_run_obs(read, mono, mono_runs, want_impure=True)
        assert got_c == ref_c and got_i == ref_i


def test_features_sparse_counts_out_matches_site_counts() -> None:
    from collections import Counter

    from muc_one_span.hybrid.phase_sites import Site, features, site_counts

    cons = synth.allele(["X"] * 10)
    spans = categorize_reads(synth.reads(cons, 40, err=0.02, seed=77), ANCH, S).spanning
    counts: dict[Site, Counter[object]] = {}
    feats, _meta = features(
        cons,
        [sp.seq for sp in spans],
        S,
        counts_out=counts,
        threads=2,
        span_reads=spans,
    )
    assert counts == site_counts(feats)
