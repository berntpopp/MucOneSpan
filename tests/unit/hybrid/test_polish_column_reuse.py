"""Unit tests for converged Columns reuse, multithreaded edlib projection, duplex POA priority, and CRAM wiring."""

from __future__ import annotations

import json
import random
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any
from unittest.mock import patch

import edlib
import pytest

from muc_one_span.classify import classify_sequence
from muc_one_span.hybrid import evidence
from muc_one_span.hybrid.align import global_columns
from muc_one_span.hybrid.evidence import event_read_support, residual_sites
from muc_one_span.hybrid.poa import get_backend
from muc_one_span.hybrid.polish import (
    consensus_concordance,
    draft_consensus,
    polish,
    polish_with_concordance,
    polish_with_projections,
    run_observation,
    sample_reads,
)
from muc_one_span.hybrid.spans import Anchors, SpanRead, categorize_reads
from muc_one_span.settings import DEFAULT_SETTINGS, HybridSettings
from tests.unit.hybrid import synth
from tests.unit.hybrid.synth import LAYOUT

S = HybridSettings()
POLISH_KW = {
    "rounds": S.polish_rounds,
    "hp_vote": S.hp_vote,
    "insertion_majority_frac": S.polish_insertion_majority_frac,
    "hp_min_run": S.hp_vote_min_run,
}
DUPC_ALLELE = synth.allele(["X"] * 5 + [synth.dupc()] + ["X"] * 6 + ["A", "B"] + ["X"] * 10)
DUPA_UNIT = next(
    seq for seq, (p, n) in synth.RD.mutated_sequences.items() if p == "X" and n == "dupA"
)
DUPA_ALLELE = synth.allele(["X"] * 5 + [DUPA_UNIT] + ["X"] * 6 + ["A", "B"] + ["X"] * 10)


@dataclass(frozen=True)
class _DuplexRead:
    name: str
    seq: str
    is_duplex: bool = False

    @property
    def length(self) -> int:
        return len(self.seq)


class _RecordingBackend:
    name = "recording"

    def __init__(self) -> None:
        self.seqs: list[str] = []

    def consensus(self, seqs: list[str]) -> str:
        self.seqs = list(seqs)
        return seqs[0]


def _spanning(allele: str, n: int, seed: int) -> list[SpanRead]:
    return categorize_reads(
        synth.reads(allele, n, err=0.02, seed=seed),
        Anchors.from_dictionary(synth.RD, S, LAYOUT),
        S,
    ).spanning


def test_polish_with_projections_reuses_converged_columns_with_zero_redundant_edlib(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    members = _spanning(DUPC_ALLELE, 40, seed=101)
    full_reads = [m.seq for m in members]
    full_strands = [m.strand for m in members]
    partial_reads = [
        r.seq for r in synth.reads(DUPC_ALLELE[:600], 6, err=0.02, seed=102, flank_bp=0)
    ]
    paired = list(zip(full_reads, full_strands, strict=True))

    calls = [0]
    orig_align = edlib.align

    def counting_align(*args: Any, **kwargs: Any) -> dict[str, Any]:
        calls[0] += 1
        return orig_align(*args, **kwargs)

    monkeypatch.setattr(edlib, "align", counting_align)

    cons, info, conc, proj_map = polish_with_projections(
        DUPC_ALLELE,
        full_reads,
        partial_reads,
        full_strands=full_strands,
        **POLISH_KW,
    )
    assert cons == DUPC_ALLELE
    assert 0.9 < conc <= 1.0
    assert info["rounds"] == [{"changes": 0, "hp_changes": 0}] * S.polish_rounds
    assert set(proj_map) == set(full_reads)
    assert set(partial_reads).isdisjoint(proj_map)
    after_polish = calls[0]
    # Converged on round 0: exactly one alignment pass over unique full + partial reads.
    assert after_polish == len(set(full_reads)) + len(set(partial_reads))

    classification = classify_sequence(cons, synth.RD)
    res_cached = residual_sites(
        cons, full_reads, S.qc_residual_af, min_run=S.qc_residual_min_run, precomputed=proj_map
    )
    assert calls[0] == after_polish  # zero edlib calls!
    sup_cached = event_read_support(cons, classification, paired, synth.RD, S, precomputed=proj_map)
    assert calls[0] == after_polish  # zero edlib calls!

    # Compare against uncached execution.
    res_plain = residual_sites(cons, full_reads, S.qc_residual_af, min_run=S.qc_residual_min_run)
    sup_plain = event_read_support(cons, classification, paired, synth.RD, S)
    assert res_cached == res_plain
    assert sup_cached == sup_plain
    assert sup_cached[0]["status"] == "supported"


def test_polish_with_projections_corrupted_and_nonconverged_last_round_match_uncached(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    members = _spanning(DUPC_ALLELE, 40, seed=103)
    full_reads = [m.seq for m in members]
    full_strands = [m.strand for m in members]
    corrupted = DUPC_ALLELE[:50] + ("A" if DUPC_ALLELE[50] != "A" else "T") + DUPC_ALLELE[51:]

    # 1-round polish changes cons on the final round, yet proj_map must still match final cons.
    cons, _info, conc, proj_map = polish_with_projections(
        corrupted,
        full_reads,
        None,
        rounds=1,
        hp_vote=S.hp_vote,
        insertion_majority_frac=S.polish_insertion_majority_frac,
        hp_min_run=S.hp_vote_min_run,
        full_strands=full_strands,
    )
    assert cons == DUPC_ALLELE
    assert conc == pytest.approx(consensus_concordance(cons, full_reads, None))

    calls = [0]
    orig_align = edlib.align

    def counting_align(*args: Any, **kwargs: Any) -> dict[str, Any]:
        calls[0] += 1
        return orig_align(*args, **kwargs)

    monkeypatch.setattr(edlib, "align", counting_align)
    extra_read = DUPC_ALLELE[:200] + "A" + DUPC_ALLELE[201:]
    res = residual_sites(
        cons,
        [*full_reads, extra_read],
        S.qc_residual_af,
        min_run=S.qc_residual_min_run,
        precomputed=proj_map,
    )
    assert calls[0] == 1  # only the uncached extra_read needed edlib
    assert res == residual_sites(
        cons, [*full_reads, extra_read], S.qc_residual_af, min_run=S.qc_residual_min_run
    )


def test_threads_1_vs_4_produce_byte_identical_polish_and_evidence() -> None:
    # >= 32 unique reads on both alleles so ThreadPoolExecutor exercises real parallel batches.
    for allele_seq in (DUPC_ALLELE, DUPA_ALLELE):
        members = _spanning(allele_seq, 60, seed=111)
        full_reads = [m.seq for m in members]
        full_strands = [m.strand for m in members]
        partial_reads = [
            r.seq for r in synth.reads(allele_seq[:650], 10, err=0.02, seed=112, flank_bp=0)
        ]
        corrupted = allele_seq[:50] + ("A" if allele_seq[50] != "A" else "T") + allele_seq[51:]

        p1 = polish(corrupted, full_reads, partial_reads, full_strands=full_strands, **POLISH_KW)
        p4 = polish(
            corrupted, full_reads, partial_reads, full_strands=full_strands, threads=4, **POLISH_KW
        )
        assert p1 == p4

        c1 = polish_with_concordance(
            corrupted, full_reads, partial_reads, full_strands=full_strands, **POLISH_KW
        )
        c4 = polish_with_concordance(
            corrupted, full_reads, partial_reads, full_strands=full_strands, threads=4, **POLISH_KW
        )
        assert c1 == c4

        pp1 = polish_with_projections(
            corrupted, full_reads, partial_reads, full_strands=full_strands, **POLISH_KW
        )
        pp4 = polish_with_projections(
            corrupted, full_reads, partial_reads, full_strands=full_strands, threads=4, **POLISH_KW
        )
        assert pp1[:3] == pp4[:3]
        assert pp1[3] == pp4[3]

        cons = pp1[0]
        res1 = residual_sites(cons, full_reads, S.qc_residual_af, min_run=S.qc_residual_min_run)
        res4 = residual_sites(
            cons, full_reads, S.qc_residual_af, min_run=S.qc_residual_min_run, threads=4
        )
        assert res1 == res4

        cls = classify_sequence(cons, synth.RD)
        paired = list(zip(full_reads, full_strands, strict=True))
        ev1 = event_read_support(cons, cls, paired, synth.RD, S)
        ev4 = event_read_support(cons, cls, paired, synth.RD, S, threads=4)
        assert json.dumps(ev1, sort_keys=True) == json.dumps(ev4, sort_keys=True)


def test_chunked_evidence_matches_across_chunk_boundary_and_threads() -> None:
    members = _spanning(DUPC_ALLELE, 300, seed=120)
    reads = [(m.seq, m.strand) for m in members]
    cls = classify_sequence(DUPC_ALLELE, synth.RD)
    pre = {m.seq: global_columns(m.seq, DUPC_ALLELE) for m in members[:40]}

    ev1 = event_read_support(DUPC_ALLELE, cls, reads, synth.RD, S, precomputed=pre, threads=1)
    ev4 = event_read_support(DUPC_ALLELE, cls, reads, synth.RD, S, precomputed=pre, threads=4)
    assert ev1 == ev4
    assert ev1[0]["status"] == "supported"


def test_is_duplex_reads_prioritized_in_poa_and_sample_reads() -> None:
    duplex = [_DuplexRead(f"dup_{i}", "A" * 100, is_duplex=True) for i in range(10)]
    simplex = [_DuplexRead(f"sim_{i}", "C" * 100, is_duplex=False) for i in range(50)]
    mixed: list[Any] = simplex + duplex

    be_exact = _RecordingBackend()
    draft_consensus(
        mixed,
        10,
        random.Random(7),
        be_exact,
        sample_window_floor_bp=S.poa_sample_window_floor_bp,
        sample_window_frac=S.poa_sample_window_frac,
    )
    assert be_exact.seqs == ["A" * 100] * 10

    be_fill = _RecordingBackend()
    draft_consensus(
        mixed,
        20,
        random.Random(7),
        be_fill,
        sample_window_floor_bp=S.poa_sample_window_floor_bp,
        sample_window_frac=S.poa_sample_window_frac,
    )
    assert len(be_fill.seqs) == 20
    assert be_fill.seqs[:10] == ["A" * 100] * 10
    assert be_fill.seqs[10:] == ["C" * 100] * 10

    # Real pyabpoa draft recovers exact consensus even when simplex reads outnumber duplex 4:1.
    noisy_simplex = [
        _DuplexRead(
            f"ns_{i}", DUPC_ALLELE[: 100 + i] + "TTTTT" + DUPC_ALLELE[105 + i :], is_duplex=False
        )
        for i in range(40)
    ]
    clean_duplex = [_DuplexRead(f"cd_{i}", DUPC_ALLELE, is_duplex=True) for i in range(10)]
    recovered = draft_consensus(
        [*noisy_simplex, *clean_duplex],
        10,
        random.Random(3),
        get_backend("pyabpoa"),
        sample_window_floor_bp=50.0,
        sample_window_frac=0.05,
    )
    assert recovered == DUPC_ALLELE

    # Simplex-only sampling matches rng.sample exactly.
    assert sample_reads(simplex, 12, random.Random(99)) == random.Random(99).sample(simplex, 12)


@pytest.mark.parametrize("suffix", [".cram", ".CRAM", ".bam", ".fastq"])
def test_pipeline_hybrid_requires_samtools_for_cram_and_bam(tmp_path: Path, suffix: str) -> None:
    from muc_one_span import pipeline
    from muc_one_span.hybrid.engine import HybridResult

    input_file = tmp_path / f"reads{suffix}"
    input_file.write_bytes(b"")
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    fake = HybridResult({"allele_1": {}}, {}, {"poa_backend": "pyabpoa"}, {})

    with (
        patch("muc_one_span.hybrid.engine.reconstruct_alleles", return_value=fake),
        patch("muc_one_span.pipeline_tail.finish_run"),
        patch("muc_one_span.tools.check_tools") as check_tools,
    ):
        pipeline._run_hybrid(out_dir, str(input_file), synth.RD, DEFAULT_SETTINGS, {}, False)

    expected = ["samtools"] if suffix.lower() in {".bam", ".cram"} else []
    check_tools.assert_called_once_with(expected)


def test_run_observation_fast_path_matches_reference_strip_edge_cases() -> None:
    cons = "CCCCACGTTTTTGGGG"
    # Full deletion of middle run (obs == 0), single base match/mismatch, boundary runs (start=0, end=len).
    for read in (
        cons,
        "CCCCACGTTTTGGGG",
        "CCCCACGTGGGG",
        "CCCCACGTTATGGGG",
        "CCCACGTTTTTGGGG",
        "CCCCACGTTTTTGGG",
        "C" + "A" + "C" + "T" * 5 + "G" * 4,
    ):
        proj = global_columns(read, cons)
        for start, end in ((0, 4), (7, 12), (12, 16)):
            base = cons[start]
            if (start > 0 and proj.cols[start - 1] != cons[start - 1]) or (
                end < len(cons) and proj.cols[end] != cons[end]
            ):
                ref_obs = None
            else:
                left = proj.t2q[start - 1] + 1 if start > 0 else proj.t2q[start]
                seg = read[left : proj.t2q[end]]
                ref_obs = len(seg) if seg.strip(base) == "" else None
            assert run_observation(read, proj, cons, start, end) == ref_obs


def test_evidence_precomputed_avoids_global_columns_when_all_cached(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fail(*_args: Any, **_kwargs: Any) -> Any:
        raise AssertionError("global_columns should not be called when all reads are precomputed")

    proj = global_columns(DUPC_ALLELE, DUPC_ALLELE)
    pre = {DUPC_ALLELE: proj}
    cls = classify_sequence(DUPC_ALLELE, synth.RD)
    monkeypatch.setattr(evidence, "global_columns", fail)
    assert (
        residual_sites(
            DUPC_ALLELE,
            [DUPC_ALLELE] * 50,
            S.qc_residual_af,
            min_run=S.qc_residual_min_run,
            precomputed=pre,
            threads=4,
        )
        == []
    )
    got = event_read_support(
        DUPC_ALLELE,
        cls,
        [(DUPC_ALLELE, "+")] * 25 + [(DUPC_ALLELE, "-")] * 25,
        synth.RD,
        replace(S, hp_stutter_model="shift"),
        precomputed=pre,
        threads=4,
    )
    assert got[0]["status"] == "supported"


def test_annotate_read_support_releases_projections_and_skips_edlib(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from muc_one_span.hybrid.engine import annotate_read_support

    def fail(*_args: Any, **_kwargs: Any) -> Any:
        raise AssertionError("global_columns should not be called when projections cover members")

    cls = classify_sequence(DUPC_ALLELE, synth.RD)
    pre = {DUPC_ALLELE: global_columns(DUPC_ALLELE, DUPC_ALLELE)}
    projections = {"allele_1": pre}
    monkeypatch.setattr(evidence, "global_columns", fail)
    out = annotate_read_support(
        "allele_1",
        DUPC_ALLELE,
        cls,
        rd=synth.RD,
        members={"allele_1": [(DUPC_ALLELE, "+")] * 25 + [(DUPC_ALLELE, "-")] * 25},
        settings=replace(S, hp_stutter_model="shift"),
        projections=projections,
        threads=4,
    )
    assert "allele_1" not in projections
    assert out["mutations_detected"][0]["read_support"]["status"] == "supported"


def test_engine_genomic_skew_gating_and_amplicon_post_slippage(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from types import SimpleNamespace

    from muc_one_span.hybrid import allele_fields, engine
    from muc_one_span.hybrid.phase import PhaseResult

    a1 = synth.allele(["X"] * 25)
    a2 = synth.allele(["X"] * 45)
    sp1 = _spanning(a1, 80, seed=201)
    sp2 = _spanning(a2, 16, seed=202)  # 5:1 skew > 3.0 threshold

    def fake_cats(*_args: Any, assay: str = "amplicon", threads: int = 1, **_kwargs: Any) -> Any:
        return SimpleNamespace(
            spanning=list(sp1 + sp2),
            left_anchored=[],
            right_anchored=[],
            internal_or_offtarget=[],
            reservoir_downsampled=False,
            counts=lambda: {
                "spanning": len(sp1) + len(sp2),
                "left_anchored": 0,
                "right_anchored": 0,
                "internal_or_offtarget": 0,
            },
        )

    def fake_split(cons: str, members: list[SpanRead], *args: Any, **kwargs: Any) -> PhaseResult:
        assert kwargs.get("threads") == 2
        return PhaseResult([members], "none")

    def fake_rs(members: Any, rd: Any, *, assay: str, primer_guard_bp: int) -> dict[str, Any]:
        return {
            "rs4072037_allele": "G",
            "predicted_n_terminal_isoform": "34_aa",
            "status": "assessed",
            "depth": len(members),
            "alt_support": len(members),
            "exploratory_research_use_only": True,
            "primer_guard_bp": primer_guard_bp,
        }

    if hasattr(S, "amplicon_primer_guard_bp"):
        h_cfg: Any = S
    else:

        @dataclass(frozen=True)
        class _HybridCfg(HybridSettings):
            amplicon_primer_guard_bp: int = 25
            genomic_skew_ratio_threshold: float = 3.0
            max_spanning_reads_cap: int = 12000
            flank_slice_bp: int = 80

        h_cfg = _HybridCfg()
    run_genomic = replace(DEFAULT_SETTINGS.run, assay="genomic", threads=2)
    settings_genomic = SimpleNamespace(
        run=run_genomic,
        hybrid=h_cfg,
        reference_layout=DEFAULT_SETTINGS.reference_layout,
    )

    monkeypatch.setattr(engine, "categorize_reads", fake_cats)
    monkeypatch.setattr(engine, "split_by_linked_sites", fake_split)
    monkeypatch.setattr(allele_fields, "extract_rs4072037_info", fake_rs, raising=False)

    fit_calls: list[Any] = []
    orig_fit = engine.fit_length_model

    def spy_fit(spans: Any, hybrid_cfg: Any, anchors: Any) -> Any:
        fit_calls.append(hybrid_cfg)
        return orig_fit(spans, hybrid_cfg, anchors)

    slip_calls: list[tuple[str, Any]] = []
    monkeypatch.setattr(engine, "fit_length_model", spy_fit)
    monkeypatch.setattr(
        engine, "recognise_slippage", lambda *a, **kw: slip_calls.append(("pre", None))
    )
    monkeypatch.setattr(
        engine,
        "verify_slippage_with_parents",
        lambda model, spans, parents, *a, **kw: (
            slip_calls.append(("post", dict(parents))),
            SimpleNamespace(reads=[]),
        )[1],
    )

    out_g = tmp_path / "genomic"
    out_g.mkdir()
    res_g = engine.reconstruct_alleles(tmp_path / "in.fastq", out_g, synth.RD, settings_genomic)  # type: ignore[arg-type]
    assert slip_calls == []
    assert fit_calls[0].dimer_recognition is False
    assert fit_calls[0].slippage_recognition is False
    assert fit_calls[0].smear_test_inter_allele is False
    assert res_g.block["reservoir_downsampled"] is False
    assert res_g.block["genomic_stoichiometry_skew"]["warning"] is True
    assert res_g.block["genomic_stoichiometry_skew"]["ratio"] == 5.0
    assert res_g.alleles["allele_1"]["rs4072037"]["primer_guard_bp"] == 0

    run_amp = replace(DEFAULT_SETTINGS.run, assay="amplicon", threads=2)
    settings_amp = SimpleNamespace(
        run=run_amp,
        hybrid=h_cfg,
        reference_layout=DEFAULT_SETTINGS.reference_layout,
    )
    out_a = tmp_path / "amplicon"
    out_a.mkdir()
    res_a = engine.reconstruct_alleles(tmp_path / "in.fastq", out_a, synth.RD, settings_amp)  # type: ignore[arg-type]
    assert [tag for tag, _ in slip_calls] == ["pre", "post"]
    post_parents = slip_calls[1][1]
    assert set(post_parents) == {0, 1}
    assert all(len(v) == 1 for v in post_parents.values())
    assert "genomic_stoichiometry_skew" not in res_a.block
    assert res_a.alleles["allele_1"]["rs4072037"]["primer_guard_bp"] == 25


def test_engine_post_polish_slippage_passes_both_equal_length_parents_and_resolves(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from types import SimpleNamespace

    from muc_one_span.hybrid import allele_fields, engine
    from muc_one_span.hybrid.lengths import LengthModel, LengthPeak
    from muc_one_span.hybrid.phase import PhaseResult

    p1 = synth.allele(["X"] * 25)
    p2 = synth.allele(["X"] * 10 + ["A"] + ["X"] * 14)
    sp1 = _spanning(p1, 30, seed=211)
    sp2 = _spanning(p2, 30, seed=212)
    sh_reads = _spanning(synth.allele(["X"] * 24), 10, seed=213)

    if hasattr(S, "amplicon_primer_guard_bp"):
        h_cfg: Any = S
    else:

        @dataclass(frozen=True)
        class _HybridCfg(HybridSettings):
            amplicon_primer_guard_bp: int = 25
            genomic_skew_ratio_threshold: float = 3.0
            max_spanning_reads_cap: int = 12000
            flank_slice_bp: int = 80

        h_cfg = _HybridCfg()

    settings = SimpleNamespace(
        run=replace(DEFAULT_SETTINGS.run, assay="amplicon", threads=2),
        hybrid=h_cfg,
        reference_layout=DEFAULT_SETTINGS.reference_layout,
    )

    def fake_cats(*_args: Any, **_kwargs: Any) -> Any:
        return SimpleNamespace(
            spanning=list(sp1 + sp2 + sh_reads),
            left_anchored=[],
            right_anchored=[],
            internal_or_offtarget=[],
            reservoir_downsampled=False,
            counts=lambda: {
                "spanning": len(sp1) + len(sp2) + len(sh_reads),
                "left_anchored": 0,
                "right_anchored": 0,
                "internal_or_offtarget": 0,
            },
        )

    def fake_fit(*_args: Any, **_kwargs: Any) -> LengthModel:
        return LengthModel(
            peaks=[LengthPeak(float(len(p1)), len(sp1) + len(sp2), list(sp1 + sp2))],
            rejected=[
                {
                    "center_bp": float(len(p1) - 60),
                    "units": 24,
                    "support": len(sh_reads),
                    "reason": "support_below_threshold",
                }
            ],
            short_products=[],
            unassigned=list(sh_reads),
            total=len(sp1) + len(sp2) + len(sh_reads),
        )

    def fake_split(cons: str, members: list[SpanRead], *args: Any, **kwargs: Any) -> PhaseResult:
        return PhaseResult([sp1, sp2], "linked_sites")

    def fake_verify(
        model: LengthModel, spans: Any, parents: dict[int, list[str]], *a: Any, **kw: Any
    ) -> Any:
        assert set(parents) == {0}
        assert len(parents[0]) == 2
        model.rejected[0]["reason"] = "pcr_slippage"
        model.unassigned = []
        model.slippage_products.extend(sh_reads)
        return SimpleNamespace(reads=list(sh_reads))

    monkeypatch.setattr(engine, "categorize_reads", fake_cats)
    monkeypatch.setattr(engine, "fit_length_model", fake_fit)
    monkeypatch.setattr(engine, "recognise_slippage", lambda *a, **kw: None)
    monkeypatch.setattr(engine, "split_by_linked_sites", fake_split)
    monkeypatch.setattr(engine, "verify_slippage_with_parents", fake_verify)
    monkeypatch.setattr(
        allele_fields,
        "extract_rs4072037_info",
        lambda members, rd, *, assay, primer_guard_bp: {"status": "unassessable_not_covered"},
        raising=False,
    )

    out_dir = tmp_path / "eq"
    out_dir.mkdir()
    res = engine.reconstruct_alleles(tmp_path / "in.fastq", out_dir, synth.RD, settings)  # type: ignore[arg-type]
    assert res.block["selection_status"] == "resolved"
    assert res.block["unassigned_spanning_reads"] == 0
    assert res.alleles["allele_1"]["selection_status"] == "resolved"


def test_residual_sites_diffs_fast_path_matches_fallback() -> None:
    from muc_one_span.hybrid.align import Columns

    cons = "ACGTACGTTTGACCATGCA" * 10
    alt = cons[:50] + "G" + cons[51:]
    reads = [cons] * 12 + [alt] * 8
    fast = residual_sites(cons, reads, S.qc_residual_af, min_run=S.qc_residual_min_run)
    p_cons = global_columns(cons, cons)
    p_alt = global_columns(alt, cons)
    manual_pre = {
        cons: Columns(p_cons.cols, p_cons.ins, p_cons.t2q, p_cons.first, p_cons.last, diffs=None),
        alt: Columns(p_alt.cols, p_alt.ins, p_alt.t2q, p_alt.first, p_alt.last, diffs=None),
    }
    slow = residual_sites(
        cons, reads, S.qc_residual_af, min_run=S.qc_residual_min_run, precomputed=manual_pre
    )
    assert fast == slow == [{"pos": 50, "ref": "C", "alt": "G", "af": 0.4, "n": 20}]


def test_event_read_support_shortlisted_peer_classes_match_full_scan(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Force C6/C7 clean obs below min_class_reads=25 by passing reads with mutated C7 boundaries
    # on a subset so lazy fallback to C5/C4 runs and matches full unshortlisted global_columns.
    cls = classify_sequence(DUPC_ALLELE, synth.RD)
    reads = [(DUPC_ALLELE, "+")] * 10 + [(DUPC_ALLELE, "-")] * 10 + [("ACGT", "+")] * 85
    cfg = replace(S, hp_stutter_min_class_reads=15)
    got_fast = event_read_support(DUPC_ALLELE, cls, reads, synth.RD, cfg, threads=2)
    monkeypatch.setattr(evidence, "global_columns", lambda r, c: global_columns(r, c))
    got_full = event_read_support(DUPC_ALLELE, cls, reads, synth.RD, cfg, threads=1)
    assert got_fast == got_full
