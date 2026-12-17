"""Round 5 adversarial regression tests for hybrid/slippage_qc.py and shifted flank QC."""

from __future__ import annotations

import math
import random
from collections import Counter

import pytest

from muc_one_span.config import apply_mutation
from muc_one_span.hybrid.align import rc
from muc_one_span.hybrid.known_events import known_event_sites
from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
from muc_one_span.hybrid.phase_sites import features
from muc_one_span.hybrid.poa import get_backend
from muc_one_span.hybrid.slippage import recognise_slippage
from muc_one_span.hybrid.slippage_qc import (
    SLIPPAGE_SMALL_SHIFTED_BINOM_MAX,
    _binom_upper_tail,
    _clean_run_excess,
    _impure_run_excess,
    _pooled_loo_bg,
    shadow_heterogeneity,
)
from muc_one_span.hybrid.spans import ReadRecord, SpanRead, categorize_reads
from tests.unit.hybrid import run_minor_synth as rms
from tests.unit.hybrid import synth
from tests.unit.hybrid import test_run_site_safety as rss
from tests.unit.hybrid.test_slippage_qc import (
    ANCH,
    UNIT,
    S,
    _ont_stutter_read,
    _rich_inner,
    _shadow_model,
    _spans_from_seq,
)

KNOWN = known_event_sites(synth.RD, S)
RSEQS = {s.upper() for s in synth.RD.repeats.values()}
BACKEND = get_backend(S.poa_backend)


def _rss_spans(seq: str, n: int, seed: int, shape: str, err: float) -> list[SpanRead]:
    rng = random.Random(seed)
    recs: list[ReadRecord] = []
    for i in range(n):
        strand = "+" if rng.random() < 0.5 else "-"
        tmpl = rss._stutter(seq, rng, rss.SHAPES[shape][strand])
        r = synth.reads(tmpl, 1, err=err, seed=rng.randrange(1 << 30), strand_mix=False)[0]
        recs.append(ReadRecord(f"r{seed}_{i}", r.seq if strand == "+" else rc(r.seq), r.qual))
    return categorize_reads(recs, ANCH, S).spanning


def _rms_spans(seq: str, n: int, seed: int, shape: str) -> list[SpanRead]:
    rng = random.Random(seed)
    recs = [rms.read(seq, shape, rng, f"m{seed}_{i}") for i in range(n)]
    return categorize_reads(recs, ANCH, S).spanning


def _rss_flank_spans(inner: list[str], n: int, seed: int, shape: str, err: float) -> list[SpanRead]:
    rng = random.Random(seed)
    recs: list[ReadRecord] = []
    for i in range(n):
        drop = rng.randrange(5, 45)
        seq = synth.allele(inner[:drop] + inner[drop + 1 :])
        strand = "+" if rng.random() < 0.5 else "-"
        tmpl = rss._stutter(seq, rng, rss.SHAPES[shape][strand])
        r = synth.reads(tmpl, 1, err=err, seed=rng.randrange(1 << 30), strand_mix=False)[0]
        recs.append(ReadRecord(f"rf{seed}_{i}", r.seq if strand == "+" else rc(r.seq), r.qual))
    return categorize_reads(recs, ANCH, S).spanning


def test_round5_binom_upper_tail_and_pooled_loo_bg_edge_cases() -> None:
    """Exact binomial tail and pooled LOO peer-rate fallback branches match closed-form math."""
    assert _binom_upper_tail(0, 10, 0.2) == 1.0
    assert _binom_upper_tail(5, 10, 1.0) == 1.0
    assert _binom_upper_tail(11, 10, 0.5) == 0.0
    assert _binom_upper_tail(3, 10, 0.0) == 0.0

    expected = sum(math.comb(14, i) * (0.05**i) * (0.95 ** (14 - i)) for i in range(4, 15))
    assert math.isclose(_binom_upper_tail(4, 14, 0.05), expected, rel_tol=1e-9)

    # Same-class LOO when n_cls >= 2.
    cls_runs = Counter({("C", 7): 3, ("C", 4): 2, ("C", 10): 1, ("G", 4): 1, ("G", 3): 1})
    cls_tot = Counter({("C", 7): 60, ("C", 4): 40, ("C", 10): 20, ("G", 4): 20, ("G", 3): 20})
    cls_obs = Counter({("C", 7, 1): 9, ("C", 4, 1): 1, ("C", 10, 1): 4, ("G", 4, 1): 3})
    base_tot = Counter({"C": 120, "G": 40})
    base_obs = Counter({("C", 1): 14, ("G", 1): 3})

    # Same-class LOO excludes current run (cnt=4, tot=20 -> peers 5/40).
    assert math.isclose(
        _pooled_loo_bg("C", 7, 1, 4, 20, cls_runs, cls_tot, cls_obs, base_tot, base_obs),
        5.5 / 41.0,
    )
    # Isolated C10 (n_cls=1) falls back to nearest-length same-base class with >=2 runs (C7: 9/60).
    assert math.isclose(
        _pooled_loo_bg("C", 10, 1, 4, 20, cls_runs, cls_tot, cls_obs, base_tot, base_obs),
        9.5 / 61.0,
    )
    # Isolated G4 with no >=2-run G class falls back to remaining same-base observations (0/20).
    assert math.isclose(
        _pooled_loo_bg("G", 4, 1, 3, 20, cls_runs, cls_tot, cls_obs, base_tot, base_obs),
        0.5 / 21.0,
    )
    # Single run of base A (p_tot == 0) returns 0.0.
    assert (
        _pooled_loo_bg(
            "A",
            4,
            1,
            3,
            20,
            Counter({("A", 4): 1}),
            Counter({("A", 4): 20}),
            Counter(),
            Counter({"A": 20}),
            Counter(),
        )
        == 0.0
    )


@pytest.mark.parametrize("depth", [14, 20, 24])
def test_round5_small_wt_hifi_and_ont_shadows_zero_fp(depth: int) -> None:
    """Must-fix #1: pure WT n=14..24 HiFi and ONT saturating shadows produce 0 FP."""
    inner = _rich_inner(26)  # 35u
    parent_seq = synth.allele(inner)
    wt_m1 = synth.allele(inner[:-1])
    parent_reads = _spans_from_seq(parent_seq, 400, seed=100)

    for label, shape, err in (("hifi", "hifi", 0.005), ("ont_sat", "ont_saturating_plus", 0.01)):
        for sd in range(5):
            sh = _rss_spans(wt_m1, depth, 7000 + depth * 100 + sd, shape, err=err)
            het = shadow_heterogeneity(
                wt_m1, sh, S, UNIT, known=KNOWN, repeat_seqs=RSEQS, allow_col_snps=False
            )
            assert not het.flagged, (label, depth, sd, het)

        # Also verify end-to-end recognise_slippage relabels cleanly at each depth.
        sh0 = _rss_spans(wt_m1, depth, 7000 + depth * 100 + 1, shape, err=err)
        model = _shadow_model(parent_seq, parent_reads, sh0, len(wt_m1), 34)
        call = recognise_slippage(
            model,
            parent_reads + sh0,
            S,
            UNIT,
            repeat_dict=synth.RD,
            parent_consensuses={0: [parent_seq]},
            backend=BACKEND,
        )
        assert call.relabeled == 1 and not model.gate_relevant_rejections, (label, depth)


@pytest.mark.parametrize("depth", [14, 20, 24])
def test_round5_small_wt_shifted_flanks_zero_fp(depth: int) -> None:
    """Must-fix #1/#2: pure WT n=14..24 shifted -1u flanks stay clean E2E (including tail C stutter)."""
    inner = _rich_inner(51)  # 60u
    parent_seq = synth.allele(inner)
    parent_reads = _spans_from_seq(parent_seq, 200, seed=900)

    # Seed 5 at n=14 and seed 0 at n=20 under HiFi specifically hit tail pure-C ins stutter.
    seeds = (0, 5) if depth == 14 else (0, 1)
    for shape, err in (("hifi", 0.005), ("ont_saturating_plus", 0.01)):
        # sd=1 at n=14 ONT previously false-fired in uncorrected run_minor_sites.
        run_seeds = (1, 3) if shape == "ont_saturating_plus" and depth == 14 else seeds
        for sd in run_seeds:
            flank = _rss_flank_spans(inner, depth, 4000 + depth * 100 + sd, shape, err=err)
            all_spans = parent_reads + flank
            model = LengthModel(
                peaks=[LengthPeak(float(len(parent_seq)), len(all_spans), list(all_spans))],
                rejected=[],
                short_products=[],
                unassigned=[],
                total=len(all_spans),
            )
            recognise_slippage(
                model,
                all_spans,
                S,
                UNIT,
                repeat_dict=synth.RD,
                parent_consensuses={0: [parent_seq]},
                backend=BACKEND,
            )
            assert not any(r.get("flank_subclone") for r in model.rejected), (shape, depth, sd)


def test_round5_n20_benign_c10_shadow_zero_fp() -> None:
    """Must-fix #1 & Should-fix #4: n=20 benign C10 (insCCC_benign) shadow exercises isolated >8 paths."""
    inner = _rich_inner(26)  # 35u (contains isolated G4@178 as well)
    c10_unit = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations["insCCC_benign"]["changes"])
    inner_c10 = [*inner[:11], c10_unit, *inner[12:]]
    parent_seq = synth.allele(inner_c10)
    wt_m1 = synth.allele(inner_c10[:-1])
    parent_reads = _spans_from_seq(parent_seq, 400, seed=533)

    for label, shape, err in (("hifi", "hifi", 0.005), ("ont_sat", "ont_saturating_plus", 0.01)):
        for sd in range(5):
            sh = _rss_spans(wt_m1, 20, 4000 + sd, shape, err=err)
            het = shadow_heterogeneity(
                wt_m1, sh, S, UNIT, known=KNOWN, repeat_seqs=RSEQS, allow_col_snps=False
            )
            assert not het.flagged, (label, sd, het)

        # End-to-end recognise_slippage verifies relabeled == 1 on benign C10 n=20 shadow.
        sh0 = _rss_spans(wt_m1, 20, 4000, shape, err=err)
        model = _shadow_model(parent_seq, parent_reads, sh0, len(wt_m1), 34)
        call = recognise_slippage(
            model,
            parent_reads + sh0,
            S,
            UNIT,
            repeat_dict=synth.RD,
            parent_consensuses={0: [parent_seq]},
            backend=BACKEND,
        )
        assert call.relabeled == 1 and not model.gate_relevant_rejections, label


@pytest.mark.parametrize("shape", ["ont", "ont_saturating"])
def test_round5_30pct_ont_inscccc_shadow_caught_10_of_10(shape: str) -> None:
    """Must-fix #1: 30% (21/70) ONT insCCCC stacked in -1u shadow is caught 10/10 (never pcr_slippage)."""
    inner = _rich_inner(26)  # 35u
    parent_seq = synth.allele(inner)
    wt_m1 = synth.allele(inner[:-1])
    units = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    units[len(synth.PRE) + 11] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["insCCCC"]["changes"]
    )
    ins4_m1 = "".join(units)

    caught = 0
    for sd in range(10):
        sh = _rms_spans(wt_m1, 49, 3000 + sd, shape) + _rms_spans(ins4_m1, 21, 3100 + sd, shape)
        if shadow_heterogeneity(
            wt_m1, sh, S, UNIT, known=KNOWN, repeat_seqs=RSEQS, allow_col_snps=False
        ).flagged:
            caught += 1
    assert caught == 10, (shape, caught)

    # Confirm E2E recognise_slippage refuses to relabel seed 0 (where C11+C12 pool across wide bins).
    parent_reads = _spans_from_seq(parent_seq, 400, seed=100)
    sh0 = _rms_spans(wt_m1, 49, 3000, shape) + _rms_spans(ins4_m1, 21, 3100, shape)
    model = _shadow_model(parent_seq, parent_reads, sh0, len(wt_m1), 34)
    call = recognise_slippage(
        model,
        parent_reads + sh0,
        S,
        UNIT,
        repeat_dict=synth.RD,
        parent_consensuses={0: [parent_seq]},
        backend=BACKEND,
    )
    assert call.relabeled == 0 and model.gate_relevant_rejections


def test_round5_4_of_14_shifted_dupc_fires_via_clean_run_excess_not_impure_fp() -> None:
    """Must-fix #2 & Should-fix #4: 4/14 shifted dupC fires at dupC via _clean_run_excess, not WT impure FP."""
    inner = _rich_inner(51)  # 60u
    wt_m1 = synth.allele(inner[:-1])
    rng = random.Random(4000)
    wt_10 = [
        _spans_from_seq(
            synth.allele(inner[: (d := rng.randrange(5, 45))] + inner[d + 1 :]), 1, seed=4100 + i
        )[0]
        for i in range(10)
    ]

    dup_site = ("run", (len(synth.PRE) + 20) * UNIT + 52)  # ('run', 1552)
    u_dup = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    u_dup[len(synth.PRE) + 20] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    reads_dup = wt_10 + _spans_from_seq("".join(u_dup), 4, seed=4500)
    ordered = sorted(reads_dup, key=lambda sp: (sp.name, sp.seq))
    seqs = [sp.seq for sp in ordered]
    clean: list[dict[tuple[str, int], int]] = []
    impure: list[dict[tuple[str, int], int]] = []
    projs = []
    _, meta = features(wt_m1, seqs, S, clean=clean, impure=impure, projections=projs)

    # Impure loop MUST NOT false-fire on WT repeat ('run', 1192) or any other site.
    imp_hits = _impure_run_excess(
        len(wt_m1),
        seqs,
        projs,
        meta,
        clean,
        impure,
        S,
        positive_only=True,
        binom_cutoff=SLIPPAGE_SMALL_SHIFTED_BINOM_MAX,
    )
    assert imp_hits == []

    # Clean peer-excess loop MUST identify the real dupC site ('run', 1552).
    cln_hits = _clean_run_excess(meta, clean, S, binom_cutoff=SLIPPAGE_SMALL_SHIFTED_BINOM_MAX)
    assert any(site == dup_site and ref == 7 and obs == 8 for site, ref, obs, *_ in cln_hits), (
        cln_hits
    )

    het = shadow_heterogeneity(
        wt_m1, reads_dup, S, UNIT, known=KNOWN, repeat_seqs=RSEQS, allow_col_snps=True
    )
    assert het.col_hits > 2 and het.flagged

    # Real 4/14 shifted insG and delinsAT are caught cleanly at ('run', 1552) via _impure_run_excess.
    for mut_name, mut_seed in (("insG", 4501), ("delinsAT", 4500)):
        u_m = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
        u_m[len(synth.PRE) + 20] = apply_mutation(
            synth.RD.repeats["X"], synth.RD.mutations[mut_name]["changes"]
        )
        rds = wt_10 + _spans_from_seq("".join(u_m), 4, seed=mut_seed)
        ord_m = sorted(rds, key=lambda sp: (sp.name, sp.seq))
        sq_m = [sp.seq for sp in ord_m]
        c_m: list[dict[tuple[str, int], int]] = []
        i_m: list[dict[tuple[str, int], int]] = []
        p_m = []
        _, mt_m = features(wt_m1, sq_m, S, clean=c_m, impure=i_m, projections=p_m)
        ih_m = _impure_run_excess(
            len(wt_m1),
            sq_m,
            p_m,
            mt_m,
            c_m,
            i_m,
            S,
            positive_only=True,
            binom_cutoff=SLIPPAGE_SMALL_SHIFTED_BINOM_MAX,
        )
        assert any(s == dup_site for s, _ in ih_m), (mut_name, ih_m)
        het_m = shadow_heterogeneity(
            wt_m1, rds, S, UNIT, known=KNOWN, repeat_seqs=RSEQS, allow_col_snps=True
        )
        assert het_m.col_hits > 2 and het_m.flagged, mut_name


@pytest.mark.parametrize(
    ("mut_name", "expected_hits"),
    [
        ("del18_31", 20),
        ("delGCCCA", 20),
        ("del3bp_pos30_benign", 0),
    ],
)
def test_round5_skewed_ont_c7_stutter_column_deletions(mut_name: str, expected_hits: int) -> None:
    """Must-fix #3: excluding downstream C7 tail gives 20/20 del18_31, 20/20 delGCCCA, 0/20 del3bp benign."""
    inner = _rich_inner(51)  # 60u
    wt_m1 = synth.allele(inner[:-1])
    u_m = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    u_m[len(synth.PRE) + 20] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations[mut_name]["changes"]
    )
    mut_seq = "".join(u_m)

    flagged = 0
    for sd in range(20):
        rng = random.Random(630 + sd)
        wt_reads = [
            _ont_stutter_read(
                synth.allele(inner[: (d := rng.randrange(5, 45))] + inner[d + 1 :]),
                "+" if i % 5 != 0 else "-",
                i,
                rng,
                c7_del_plus=0.65,
                c7_del_minus=0.15,
            )
            for i in range(42)
        ]
        mut_reads = [
            _ont_stutter_read(
                mut_seq,
                "+" if i % 5 != 0 else "-",
                100 + i,
                rng,
                c7_del_plus=0.65,
                c7_del_minus=0.15,
            )
            for i in range(28)
        ]
        het = shadow_heterogeneity(
            wt_m1,
            wt_reads + mut_reads,
            S,
            UNIT,
            known=KNOWN,
            repeat_seqs=RSEQS,
            allow_col_snps=True,
        )
        assert het.col_hits > 2
        if het.flagged:
            flagged += 1
    assert flagged == expected_hits, (mut_name, flagged)


def test_round5_shifted_flank_defensive_guards() -> None:
    """Defensive shifted-flank guards: mixed 1-bp ins, 59-bp POA artifact, and near_benign skip."""
    inner = _rich_inner(51)  # 60u
    wt_m1 = synth.allele(inner[:-1])
    # (a) Mixed unrelated 1-bp insertions ('G' x 2 + 'T' x 1) at the same slot must NOT pool to flag.
    alt_a = synth.allele(inner[:10] + inner[11:])  # creates col_hits > 2 against wt_m1
    slot = (len(synth.PRE) + 20) * UNIT + 25
    wt_base = [
        SpanRead(f"w{i}", wt_m1 if i < 6 else alt_a, 30.0, "+" if i % 2 == 0 else "-", 0, "motif")
        for i in range(11)
    ]
    mixed_ins = [
        SpanRead("ig0", wt_m1[:slot] + "G" + wt_m1[slot:], 30.0, "+", 0, "motif"),
        SpanRead("ig1", wt_m1[:slot] + "G" + wt_m1[slot:], 30.0, "-", 0, "motif"),
        SpanRead("it0", wt_m1[:slot] + "T" + wt_m1[slot:], 30.0, "+", 0, "motif"),
    ]
    het_mix = shadow_heterogeneity(
        wt_m1, wt_base + mixed_ins, S, UNIT, known=KNOWN, repeat_seqs=RSEQS, allow_col_snps=True
    )
    assert het_mix.col_hits > 2 and not het_mix.flagged

    # (b) 1-bp consensus deletion (59-bp repeat in cons) must NOT flag canonical 60-bp WT reads as +1.
    del_pos = (len(synth.PRE) + 20) * UNIT + 35
    cons_59 = wt_m1[:del_pos] + wt_m1[del_pos + 1 :]
    reads_poa = [
        SpanRead(
            f"p{i}",
            cons_59 if i < 7 else (wt_m1 if i < 11 else alt_a),
            30.0,
            "+" if i % 2 == 0 else "-",
            0,
            "motif",
        )
        for i in range(14)
    ]
    het_poa = shadow_heterogeneity(
        cons_59, reads_poa, S, UNIT, known=KNOWN, repeat_seqs=RSEQS, allow_col_snps=True
    )
    assert het_poa.col_hits > 2 and not het_poa.flagged

    # (c) benign_repeats suppresses shifted-flank flagging at the parent benign repeat index.
    u_dup = [synth.RD.repeats[u] for u in [*synth.PRE, *inner[:-1], *synth.POST]]
    u_dup[len(synth.PRE) + 20] = apply_mutation(
        synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"]
    )
    dup_seq = "".join(u_dup)
    reads_ben = [
        SpanRead(
            f"b{i}",
            dup_seq if i < 4 else (wt_m1 if i < 9 else alt_a),
            30.0,
            "+" if i % 2 == 0 else "-",
            0,
            "motif",
        )
        for i in range(14)
    ]
    benign_rep = len(synth.PRE) + 20 + 1  # 1-based repeat index of inner[20]
    het_ben = shadow_heterogeneity(
        wt_m1,
        reads_ben,
        S,
        UNIT,
        known=KNOWN,
        repeat_seqs=RSEQS,
        allow_col_snps=True,
        benign_repeats={benign_rep},
    )
    assert het_ben.col_hits > 2 and not het_ben.flagged


@pytest.mark.parametrize(
    "mode", ["wt_15pct", "c10_other_15pct", "c10_adj_15pct", "c8_other_15pct", "c8_adj_15pct"]
)
def test_15pct_dupc_mosaic_inside_polyclonal_wt_c10_or_c8_shadow_never_dismissed(mode: str) -> None:
    """0-FN: 15% (9/60) de novo dupC mosaic inside polyclonal WT, C10, or C8 -1u shadows always fails closed."""
    from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
    from muc_one_span.hybrid.slippage import verify_slippage_with_parents
    from tests.unit.hybrid.test_slippage import _poly_reads, _rich_inner, _spans_from_seq

    in_35 = _rich_inner(26)
    c10 = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations["insCCC_benign"]["changes"])
    c8 = apply_mutation(synth.RD.repeats["X"], synth.RD.mutations["dupC"]["changes"])
    if mode.startswith("wt"):
        parent_in, skip = in_35, None
        mos_in = [*in_35[:5], c8, *in_35[6:-1]]
    elif mode.startswith("c10"):
        parent_in, skip = [*in_35[:11], c10, *in_35[12:]], 11
        mos_in = (
            [*parent_in[:10], c8, c10, *parent_in[12:-1]]
            if "adj" in mode
            else [*parent_in[:5], c8, *parent_in[6:-1]]
        )
    else:
        parent_in, skip = [*in_35[:11], c8, *in_35[12:]], 11
        mos_in = (
            [*parent_in[:10], c8, c8, *parent_in[12:-1]]
            if "adj" in mode
            else [*parent_in[:5], c8, *parent_in[6:-1]]
        )
    parent_seq = synth.allele(parent_in)
    p_sp = _spans_from_seq(parent_seq, 400, seed=401)
    sh_sp = _poly_reads(parent_in, 51, 402, skip_idx=skip) + _spans_from_seq(
        synth.allele(mos_in), 9, seed=403
    )
    m = LengthModel(
        peaks=[LengthPeak(float(len(parent_seq)), 400, list(p_sp))],
        rejected=[
            {
                "center_bp": float(len(parent_seq) - UNIT),
                "units": 34,
                "support": 60,
                "reason": "support_below_threshold",
            }
        ],
        short_products=[],
        unassigned=[],
        total=460,
    )
    call = verify_slippage_with_parents(
        m, p_sp + sh_sp, {0: [parent_seq]}, S, UNIT, repeat_dict=synth.RD
    )
    assert call.relabeled == 0
    assert len(m.gate_relevant_rejections) == 1


def test_verify_slippage_with_parents_refreshes_flanks_and_preserves_minus1() -> None:
    """Post-phase verify_slippage_with_parents strips stale flank_subclone entries and resolves -2u using seeded -1u."""
    import random

    from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
    from muc_one_span.hybrid.slippage import SLIPPAGE_REASON, verify_slippage_with_parents
    from tests.unit.hybrid.test_slippage import _rich_inner, _spans_from_seq

    in_a = _rich_inner(26)  # 35u
    in_b = list(in_a)
    in_b[8], in_b[14], in_b[20] = "E", "A", "C"
    pa, pb = synth.allele(in_a), synth.allele(in_b)

    p_sp = _spans_from_seq(pa, 250, seed=501) + _spans_from_seq(pb, 250, seed=502)
    rng1, rng2 = random.Random(503), random.Random(504)
    m1_recs = [
        rec
        for i in range(60)
        for drop in [rng1.randrange(len(in_a))]
        for rec in synth.reads(
            synth.allele(in_a[:drop] + in_a[drop + 1 :]), 1, err=0.005, seed=50300 + i
        )
    ]
    m2_recs = [
        rec
        for i in range(20)
        for drop in [set(rng2.sample(range(len(in_b)), 2))]
        for rec in synth.reads(
            synth.allele([u for k, u in enumerate(in_b) if k not in drop]),
            1,
            err=0.005,
            seed=50400 + i,
        )
    ]
    m1_sp = categorize_reads(m1_recs, ANCH, S).spanning
    m2_sp = categorize_reads(m2_recs, ANCH, S).spanning

    m = LengthModel(
        peaks=[LengthPeak(float(len(pa)), len(p_sp), list(p_sp))],
        rejected=[
            {
                "center_bp": float(len(pa) - UNIT),
                "units": 34,
                "support": 60,
                "reason": SLIPPAGE_REASON,
                "delta_units": -1,
            },
            {
                "center_bp": float(len(pa) - 2 * UNIT),
                "units": 33,
                "support": 20,
                "reason": "support_below_threshold",
            },
            {
                "center_bp": float(len(pa) + UNIT),
                "units": 36,
                "support": 15,
                "reason": "support_below_threshold",
                "flank_subclone": True,
            },
        ],
        short_products=[],
        unassigned=[],
        slippage_products=list(m1_sp),
        total=len(p_sp) + len(m1_sp) + len(m2_sp),
    )
    call = verify_slippage_with_parents(
        m, p_sp + m1_sp + m2_sp, {0: [pa, pb]}, S, UNIT, repeat_dict=synth.RD
    )
    assert call.relabeled == 1
    assert not any(r.get("flank_subclone") for r in m.rejected)
    assert len(m.slippage_products) == len(m1_sp) + len(m2_sp)
    assert m.gate_relevant_rejections == []
