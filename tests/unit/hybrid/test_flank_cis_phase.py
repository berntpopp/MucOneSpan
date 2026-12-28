"""Wave-2 primer-safe flanking heterozygous SNP cis-phasing and rs4072037 isoform tests."""

from __future__ import annotations

import dataclasses
import random
from dataclasses import dataclass
from typing import Any

import pytest

from muc_one_span.hybrid.allele_fields import extract_rs4072037_info, located_site
from muc_one_span.hybrid.phase import split_by_linked_sites
from muc_one_span.hybrid.phase_sites import features, run_observations, selected_features
from muc_one_span.hybrid.spans import PHRED_OFFSET, SpanRead
from muc_one_span.settings import HybridSettings
from tests.unit.hybrid import run_minor_synth as rms
from tests.unit.hybrid import synth
from tests.unit.hybrid import test_single_event as base

S = HybridSettings()
UNIT_BP = synth.RD.repeat_length_bp
INNER_45U = ["X"] * (45 - len(synth.PRE) - len(synth.POST))
_SPAN_HAS_FLANKS = any(f.name == "left_flank" for f in dataclasses.fields(SpanRead))


@dataclass(frozen=True)
class _Wave2Span:
    name: str
    seq: str
    mean_q: float
    strand: str
    anchor_edits: int
    anchor_basis: str
    left_flank: str = ""
    right_flank: str = ""
    left_flank_qual: str = ""
    right_flank_qual: str = ""
    is_duplex: bool = False
    primer_guard_bp: int = 25
    raw_left_flank_len: int = 0

    @property
    def length(self) -> int:
        return len(self.seq)


def _make_span(
    name: str,
    seq: str,
    strand: str,
    *,
    mean_q: float = 20.0,
    left_flank: str = "",
    right_flank: str = "",
    left_flank_qual: str = "",
    right_flank_qual: str = "",
    primer_guard_bp: int = 0,
    raw_left_flank_len: int | None = None,
) -> Any:
    raw_len = len(left_flank) if raw_left_flank_len is None else raw_left_flank_len
    kwargs: dict[str, Any] = {
        "left_flank": left_flank,
        "right_flank": right_flank,
        "left_flank_qual": left_flank_qual or "5" * len(left_flank),
        "right_flank_qual": right_flank_qual or "5" * len(right_flank),
        "is_duplex": False,
        "primer_guard_bp": primer_guard_bp,
        "raw_left_flank_len": raw_len,
    }
    span_cls: Any = SpanRead if _SPAN_HAS_FLANKS else _Wave2Span
    return span_cls(name, seq, mean_q, strand, 0, "motif", **kwargs)


def _mutated_left_flank(flank_bp: int = 80, offset_1based: int = 37, alt: str = "A") -> str:
    ref = str(synth.RD.flanking_left[-flank_bp:])
    idx = len(ref) - offset_1based
    return ref[:idx] + alt + ref[idx + 1 :]


def _genomic_reads(
    prefix: str,
    vntr_seq: str,
    n: int,
    *,
    left_template: str,
    right_template: str,
    err: float,
    seed: int,
    qual_phred: int = 20,
    del_c_run_frac: float = 0.0,
) -> list[Any]:
    rng = random.Random(seed)
    q_ch = chr(qual_phred + PHRED_OFFSET)
    out = []
    for i in range(n):
        lf = left_template
        if del_c_run_frac and rng.random() < del_c_run_frac:
            # Simulate ONT homopolymer deletion in the -14..-11 CCCC run.
            c_idx = len(lf) - 14
            lf = lf[:c_idx] + lf[c_idx + 1 :]
        lf_noisy = synth._noisy(lf, err, rng) if err else lf
        rf_noisy = synth._noisy(right_template, err, rng) if err else right_template
        vntr_noisy = synth._noisy(vntr_seq, err, rng) if err else vntr_seq
        strand = "+" if i % 2 == 0 else "-"
        out.append(
            _make_span(
                f"{prefix}_{i}",
                vntr_noisy,
                strand,
                mean_q=float(qual_phred),
                left_flank=lf_noisy,
                right_flank=rf_noisy,
                left_flank_qual=q_ch * len(lf_noisy),
                right_flank_qual=q_ch * len(rf_noisy),
                primer_guard_bp=0,
                raw_left_flank_len=len(lf_noisy),
            )
        )
    return out


def _misgrouped(groups: list[list[Any]], first_names: set[str]) -> int:
    wrong = 0
    for g in groups:
        own = sum(m.name in first_names for m in g)
        wrong += min(own, len(g) - own)
    return wrong


@pytest.mark.parametrize(
    ("n_g", "n_a", "err"),
    [(40, 40, 0.0), (200, 200, 0.0), (200, 200, 0.02), (60, 20, 0.01), (20, 60, 0.01)],
)
def test_genomic_equal_length_45u_rs4072037_phases_cis_and_isoforms(
    n_g: int, n_a: int, err: float
) -> None:
    """Identical 45u/45u VNTRs with heterozygous rs4072037 G/A phase cleanly in cis."""
    vntr = synth.allele(INNER_45U)
    lf_g = synth.RD.flanking_left[-80:]
    lf_a = _mutated_left_flank(80, 37, "A")
    rf = synth.RD.flanking_right[:80]
    g_reads = _genomic_reads(
        "g", vntr, n_g, left_template=lf_g, right_template=rf, err=err, seed=101, del_c_run_frac=0.3
    )
    a_reads = _genomic_reads(
        "a", vntr, n_a, left_template=lf_a, right_template=rf, err=err, seed=102, del_c_run_frac=0.3
    )
    members = g_reads + a_reads
    res = split_by_linked_sites(vntr, members, S, random.Random(S.seed), repeat_dict=synth.RD)
    assert res.basis == "linked_sites"
    assert len(res.groups) == 2
    g_names = {m.name for m in g_reads}
    max_err_misgroup = 0 if err == 0.0 else round(0.02 * len(members))
    assert _misgrouped(res.groups, g_names) <= max_err_misgroup

    iso_calls = [
        extract_rs4072037_info(g, synth.RD, assay="genomic", primer_guard_bp=0) for g in res.groups
    ]
    by_allele = {c["rs4072037_allele"]: c for c in iso_calls}
    assert set(by_allele) == {"G", "A"}
    assert by_allele["G"]["predicted_n_terminal_isoform"] == "34_aa"
    assert by_allele["A"]["predicted_n_terminal_isoform"] == "43_aa"
    for call in iso_calls:
        assert call["status"] == "assessed"
        assert call["exploratory_research_use_only"] is True
        assert call["depth"] >= 15
    assert by_allele["A"]["alt_support"] >= 15
    assert by_allele["G"]["alt_support"] <= 2


def test_combined_dupc_and_rs4072037_phases_cis() -> None:
    """Combined 45u dupC+G / 45u WT+A phases via linked VNTR + flanking sites."""
    wt_inner = list(INNER_45U)
    dupc_inner = [*INNER_45U[:15], synth.dupc(), *INNER_45U[16:]]
    vntr_wt = synth.allele(wt_inner)
    vntr_dupc = synth.allele(dupc_inner)
    lf_g = synth.RD.flanking_left[-80:]
    lf_a = _mutated_left_flank(80, 37, "A")
    rf = synth.RD.flanking_right[:80]
    dupc_g = _genomic_reads(
        "dupc_g", vntr_dupc, 40, left_template=lf_g, right_template=rf, err=0.002, seed=201
    )
    wt_a = _genomic_reads(
        "wt_a", vntr_wt, 40, left_template=lf_a, right_template=rf, err=0.002, seed=202
    )
    members = dupc_g + wt_a
    res = split_by_linked_sites(vntr_wt, members, S, random.Random(S.seed), repeat_dict=synth.RD)
    assert res.basis == "linked_sites"
    assert len(res.groups) == 2
    assert any(s["site"] == ("flank_left", 37) for s in res.sites)
    assert _misgrouped(res.groups, {m.name for m in dupc_g}) == 0

    for g in res.groups:
        info = extract_rs4072037_info(g, synth.RD, assay="genomic", primer_guard_bp=0)
        dupc_frac = sum(m.name.startswith("dupc_g") for m in g) / len(g)
        if dupc_frac > 0.5:
            assert info["rs4072037_allele"] == "G"
            assert info["predicted_n_terminal_isoform"] == "34_aa"
        else:
            assert info["rs4072037_allele"] == "A"
            assert info["predicted_n_terminal_isoform"] == "43_aa"


def test_amplicon_primer_overlap_is_unassessable_and_never_fabricated() -> None:
    """Amplicon reads whose primer covers -37 bp return unassessable_primer_overlap."""
    vntr = synth.allele(INNER_45U)
    # 45 bp physical flank with 25 bp primer guard leaves only 20 primer-safe bases (< 37).
    lf_20_g = synth.RD.flanking_left[-20:]
    # Even if an unguarded primer forced G on one allele and A on the other before masking,
    # the primer-safe slice only sees the 20 bases proximal to motif 1.
    members = [
        _make_span(
            f"amp_{i}",
            vntr,
            "+" if i % 2 == 0 else "-",
            left_flank=lf_20_g,
            right_flank=synth.RD.flanking_right[:20],
            primer_guard_bp=25,
            raw_left_flank_len=45,
        )
        for i in range(40)
    ]
    info = extract_rs4072037_info(members, synth.RD, assay="amplicon", primer_guard_bp=25)
    assert info == {
        "rs4072037_allele": None,
        "predicted_n_terminal_isoform": None,
        "status": "unassessable_primer_overlap",
        "depth": 0,
        "alt_support": 0,
        "exploratory_research_use_only": True,
    }
    res = split_by_linked_sites(vntr, members, S, random.Random(S.seed))
    assert res.basis == "none" and len(res.groups) == 1


def test_short_reads_and_insufficient_depth_return_unassessable_not_covered() -> None:
    """Reads not reaching -37 bp or < 5 covered reads return unassessable_not_covered."""
    vntr = synth.allele(INNER_45U)
    short = [
        _make_span(
            f"short_{i}",
            vntr,
            "+",
            left_flank=synth.RD.flanking_left[-20:],
            primer_guard_bp=0,
            raw_left_flank_len=20,
        )
        for i in range(20)
    ]
    assert extract_rs4072037_info(short, synth.RD, assay="genomic", primer_guard_bp=0) == {
        "rs4072037_allele": None,
        "predicted_n_terminal_isoform": None,
        "status": "unassessable_not_covered",
        "depth": 0,
        "alt_support": 0,
        "exploratory_research_use_only": True,
    }

    shallow = [
        _make_span(
            f"low_{i}",
            vntr,
            "+",
            left_flank=synth.RD.flanking_left[-80:],
            primer_guard_bp=0,
            raw_left_flank_len=80,
        )
        for i in range(4)
    ]
    low_info = extract_rs4072037_info(shallow, synth.RD, assay="genomic", primer_guard_bp=0)
    assert low_info["status"] == "unassessable_not_covered"
    assert low_info["rs4072037_allele"] is None
    assert low_info["depth"] == 4

    # Unphased 50/50 mixture (< 0.7 majority) also stays unassessable rather than guessing.
    mixed = [
        _make_span(
            f"m_{i}",
            vntr,
            "+",
            left_flank=synth.RD.flanking_left[-80:] if i < 10 else _mutated_left_flank(80, 37, "A"),
            primer_guard_bp=0,
            raw_left_flank_len=80,
        )
        for i in range(20)
    ]
    mix_info = extract_rs4072037_info(mixed, synth.RD, assay="genomic", primer_guard_bp=0)
    assert mix_info["status"] == "unassessable_not_covered"
    assert mix_info["rs4072037_allele"] is None


@pytest.mark.parametrize("geno", ["G", "A"])
@pytest.mark.parametrize("err", [0.02, 0.05])
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_homozygotes_with_sequencing_noise_never_false_split(
    geno: str, err: float, seed: int
) -> None:
    """Homozygous G/G or A/A with 2-5% sequencing errors and stutter produce zero false splits."""
    vntr = synth.allele(INNER_45U)
    lf = synth.RD.flanking_left[-80:] if geno == "G" else _mutated_left_flank(80, 37, "A")
    rf = synth.RD.flanking_right[:80]
    members = _genomic_reads(
        f"hom_{geno}",
        vntr,
        80,
        left_template=lf,
        right_template=rf,
        err=err,
        seed=seed * 100 + ord(geno),
        del_c_run_frac=0.25,
    )
    res = split_by_linked_sites(vntr, members, S, random.Random(S.seed), repeat_dict=synth.RD)
    assert res.basis == "none", res.sites
    assert len(res.groups) == 1


def test_homopolymer_flank_low_phred_and_stranded_noise_are_rejected() -> None:
    """Homopolymer >= 4 bp flank sites, low-Phred errors, and strand-biased noise never split."""
    vntr = synth.allele(INNER_45U)
    lf_ref = synth.RD.flanking_left[-80:]
    rf_ref = synth.RD.flanking_right[:80]

    # 1. Variant inside CCCC run (-14..-11, 0-based index 66..69 in 80 bp flank -> -14)
    lf_hp = _mutated_left_flank(80, 13, "T")
    hp_reads = _genomic_reads(
        "hp_var", vntr, 30, left_template=lf_hp, right_template=rf_ref, err=0.0, seed=11
    ) + _genomic_reads(
        "hp_ref", vntr, 30, left_template=lf_ref, right_template=rf_ref, err=0.0, seed=12
    )
    res_hp = split_by_linked_sites(vntr, hp_reads, S, random.Random(S.seed), repeat_dict=synth.RD)
    assert res_hp.basis == "none"

    # 2. Low-Phred (Q2) artifact at -37 on 30% of reads
    lf_a = _mutated_left_flank(80, 37, "A")
    low_q = _genomic_reads(
        "lq", vntr, 24, left_template=lf_a, right_template=rf_ref, err=0.0, seed=13, qual_phred=2
    ) + _genomic_reads(
        "hq", vntr, 56, left_template=lf_ref, right_template=rf_ref, err=0.0, seed=14, qual_phred=30
    )
    res_lq = split_by_linked_sites(vntr, low_q, S, random.Random(S.seed), repeat_dict=synth.RD)
    assert res_lq.basis == "none"

    # 3. Strand-biased artifact on "+" strand only
    strand_bad = [
        _make_span(f"sp_{i}", vntr, "+", left_flank=lf_a if i < 20 else lf_ref, right_flank=rf_ref)
        for i in range(40)
    ] + [_make_span(f"sm_{i}", vntr, "-", left_flank=lf_ref, right_flank=rf_ref) for i in range(40)]
    res_sb = split_by_linked_sites(vntr, strand_bad, S, random.Random(S.seed), repeat_dict=synth.RD)
    assert res_sb.basis == "none"


def test_threads_1_and_4_are_bit_identical_for_features_and_split() -> None:
    """Multi-threaded projections (>= 32 reads) match single-threaded results identically."""
    vntr = synth.allele(INNER_45U)
    lf_g = synth.RD.flanking_left[-80:]
    lf_a = _mutated_left_flank(80, 37, "A")
    rf = synth.RD.flanking_right[:80]
    members = _genomic_reads(
        "tg", vntr, 200, left_template=lf_g, right_template=rf, err=0.015, seed=301
    ) + _genomic_reads("ta", vntr, 200, left_template=lf_a, right_template=rf, err=0.015, seed=302)
    seqs = [m.seq for m in members]

    c1: list[dict[tuple[str, int], int]] = []
    i1: list[dict[tuple[str, int], int]] = []
    q1: list[dict[tuple[str, int], int]] = []
    f1, m1 = features(
        vntr, seqs, S, clean=c1, impure=i1, span_reads=members, flank_quals=q1, threads=1
    )
    c4: list[dict[tuple[str, int], int]] = []
    i4: list[dict[tuple[str, int], int]] = []
    q4: list[dict[tuple[str, int], int]] = []
    f4, m4 = features(
        vntr, seqs, S, clean=c4, impure=i4, span_reads=members, flank_quals=q4, threads=4
    )
    assert (f1, m1, c1, i1, q1) == (f4, m4, c4, i4, q4)

    wanted = {("flank_left", 37), ("col", 10)}
    assert selected_features(vntr, seqs, wanted, S, span_reads=members, threads=1) == (
        selected_features(vntr, seqs, wanted, S, span_reads=members, threads=4)
    )
    assert run_observations(vntr, seqs, S, threads=1) == run_observations(vntr, seqs, S, threads=4)

    res1 = split_by_linked_sites(vntr, members, S, random.Random(S.seed), threads=1)
    res4 = split_by_linked_sites(vntr, members, S, random.Random(S.seed), threads=4)
    assert res1 == res4


def test_located_site_and_phase_attach_exact_strand_counts() -> None:
    """located_site preserves strand counts/source and phase.py attaches them on run_minor."""
    cand = {
        "site": ("run", 300),
        "major": 7,
        "minor": 8,
        "af": 0.15,
        "n": 200,
        "minor_reads": 30,
        "plus_reads": 16,
        "minus_reads": 14,
        "source": "run_minor",
        "share": 0.18,
        "share_lower_bound": 0.11,
    }
    loc = located_site(cand, UNIT_BP)
    assert loc["repeat"] == 6
    assert loc["plus_reads"] == 16
    assert loc["minus_reads"] == 14
    assert loc["minor_reads"] == 30
    assert loc["n"] == 200
    assert loc["source"] == "run_minor"
    assert loc["share"] == 0.18
    assert loc["share_lower_bound"] == 0.11

    assert (
        located_site({"site": ("ins", 60), "major": "", "minor": "A", "af": 0.3}, UNIT_BP)["repeat"]
        == 1
    )
    assert (
        located_site({"site": ("flank_left", 37), "major": "G", "minor": "A", "af": 0.5}, UNIT_BP)[
            "repeat"
        ]
        is None
    )
    bad_rd = dataclasses.replace(synth.RD, flanking_left="ACGT")
    assert (
        extract_rs4072037_info([], bad_rd, assay="genomic", primer_guard_bp=0)["status"]
        == "unassessable_not_covered"
    )

    # End-to-end check on phase.py run_minor candidate strand counts.
    records = rms.minority("hifi", 0.30, 600, 0, "two_peak")
    long_vntr = synth.allele(rms.LONG)
    from muc_one_span.hybrid.lengths import fit_length_model
    from muc_one_span.hybrid.spans import categorize_reads

    spans = categorize_reads(records, base.ANCH, S).spanning
    peak = max(fit_length_model(spans, S, base.ANCH).peaks, key=lambda p: p.center_bp)
    res = split_by_linked_sites(long_vntr, peak.members, S, random.Random(S.seed))
    assert res.basis == "none" and res.run_minor
    top_rm = res.run_minor[0]
    assert top_rm["minor_reads"] == top_rm["plus_reads"] + top_rm["minus_reads"]
    assert top_rm["n"] >= top_rm["minor_reads"] > 0
    loc_rm = located_site(top_rm, UNIT_BP)
    assert loc_rm["plus_reads"] == top_rm["plus_reads"]
    assert loc_rm["minus_reads"] == top_rm["minus_reads"]
    assert loc_rm["minor_reads"] == top_rm["minor_reads"]
    assert loc_rm["n"] == top_rm["n"]


def test_right_flank_snp_phases_equal_length_alleles_cis() -> None:
    """A primer-safe downstream right-flank heterozygous SNP also phases equal-length 45u/45u."""
    vntr = synth.allele(INNER_45U)
    lf = synth.RD.flanking_left[-80:]
    rf_ref = synth.RD.flanking_right[:80]
    # Position +20 (0-based index 19) in right_flank is non-homopolymer.
    alt = next(b for b in "ACGT" if b != rf_ref[19])
    rf_alt = rf_ref[:19] + alt + rf_ref[20:]
    r1 = _genomic_reads(
        "rf1", vntr, 40, left_template=lf, right_template=rf_ref, err=0.002, seed=401
    )
    r2 = _genomic_reads(
        "rf2", vntr, 40, left_template=lf, right_template=rf_alt, err=0.002, seed=402
    )
    res = split_by_linked_sites(vntr, r1 + r2, S, random.Random(S.seed), repeat_dict=synth.RD)
    assert res.basis == "linked_sites"
    assert len(res.groups) == 2
    assert any(s["site"] == ("flank_right", 20) for s in res.sites)
    assert _misgrouped(res.groups, {m.name for m in r1}) == 0


def test_run_excess_strand_counts_and_muc1_fs_preserved() -> None:
    """phase.py populates strand counts on run_excess and Exon-2 muc1_fs_translated_aa stays untouched."""
    from muc_one_span.hybrid.spans import categorize_reads
    from muc_one_span.muc1_fs import analyze_exon2_frameshift
    from tests.unit.hybrid import test_run_site_safety as rss

    spans = categorize_reads(rss._het(0), base.ANCH, S).spanning
    res = split_by_linked_sites(synth.allele(rss.WILD_TYPE), spans, S, random.Random(S.seed))
    assert res.basis == "none" and res.run_excess
    re0 = res.run_excess[0]
    assert re0["minor_reads"] == re0["plus_reads"] + re0["minus_reads"]
    assert re0["n"] >= re0["minor_reads"] > 0

    dupc_inner = [*INNER_45U[:15], synth.dupc(), *INNER_45U[16:]]
    symbols = [*synth.PRE, *["X"] * len(INNER_45U), *synth.POST]
    lengths = [len(synth.RD.repeats[s]) for s in symbols]
    lengths[len(synth.PRE) + 15] = len(synth.dupc())
    fs = analyze_exon2_frameshift(
        synth.allele(dupc_inner),
        synth.RD.flanking_right,
        repeat_symbols=symbols,
        repeat_lengths=lengths,
        repeats_dict=synth.RD.repeats,
    )
    assert fs.produces_muc1_fs is True
    assert fs.muc1_fs_translated_aa > 0


def test_project_flank_side_records_phred_zero_and_blocks_low_qual_site() -> None:
    """Phred 0 ('!') is recorded on both exact and aligned flank paths and fails quality gating."""
    from muc_one_span.hybrid.allele_fields import project_flank_side

    ref = str(synth.RD.flanking_left[-80:]).upper()
    ref_rev = ref[::-1]
    allowed = {37}

    # Exact fast-path with Phred 0 ('!') at every position
    row_exact, q_exact = project_flank_side(
        ref, "!" * len(ref), ref_rev, "flank_left", allowed, reverse=True
    )
    assert row_exact[("flank_left", 37)] == ref_rev[36]
    assert q_exact[("flank_left", 37)] == 0

    # Edlib alignment path (SNP at -37) with Phred 0 ('!')
    lf_a = _mutated_left_flank(80, 37, "A").upper()
    row_aln, q_aln = project_flank_side(
        lf_a, "!" * len(lf_a), ref_rev, "flank_left", allowed, reverse=True
    )
    assert row_aln[("flank_left", 37)] == "A"
    assert q_aln[("flank_left", 37)] == 0

    # End-to-end: all minor carriers at Phred 0 ('!') must be rejected by _flank_qual_ok
    vntr = synth.allele(INNER_45U)
    rf_ref = synth.RD.flanking_right[:80]
    ph0_reads = _genomic_reads(
        "ph0", vntr, 24, left_template=lf_a, right_template=rf_ref, err=0.0, seed=15, qual_phred=0
    ) + _genomic_reads(
        "hq", vntr, 56, left_template=ref, right_template=rf_ref, err=0.0, seed=16, qual_phred=30
    )
    res_ph0 = split_by_linked_sites(vntr, ph0_reads, S, random.Random(S.seed), repeat_dict=synth.RD)
    assert res_ph0.basis == "none"


def test_flank_consensus_tie_breaks_modal_len_deterministically() -> None:
    """Equal-count flank lengths >= 0.8 * max_len pick the longer modal length regardless of order."""
    from muc_one_span.hybrid.allele_fields import _flank_consensus

    vntr = synth.allele(INNER_45U)
    lf_long = str(synth.RD.flanking_left[-80:]).upper()
    lf_short = str(synth.RD.flanking_left[-70:]).upper()
    rf_long = str(synth.RD.flanking_right[:80]).upper()
    rf_short = str(synth.RD.flanking_right[:70]).upper()

    left_reads = [
        _make_span("a", vntr, "+", left_flank=lf_short, right_flank=rf_short),
        _make_span("b", vntr, "+", left_flank=lf_short, right_flank=rf_short),
        _make_span("c", vntr, "+", left_flank=lf_long, right_flank=rf_long),
        _make_span("d", vntr, "+", left_flank=lf_long, right_flank=rf_long),
    ]
    assert _flank_consensus(left_reads, "left_flank", reverse=True) == lf_long
    assert _flank_consensus(list(reversed(left_reads)), "left_flank", reverse=True) == lf_long
    assert _flank_consensus(left_reads, "right_flank", reverse=False) == rf_long
    assert _flank_consensus(list(reversed(left_reads)), "right_flank", reverse=False) == rf_long
