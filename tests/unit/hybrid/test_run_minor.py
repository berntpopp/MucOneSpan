"""A within-peak run-length minority above the expected stutter blocks NEGATIVE.

The shape: two length peaks, and inside one allele's
peak a real minority haplotype (mosaicism, a third haplotype, a chimera) carrying dupC
(an X unit's C7 run read as C8) at 15-30% of that allele's reads, with realistic run
stutter. Its C8 share stays below every earlier run floor (``phase_run_bg_multiplier``
and the single-peak-only 15g ``phase_run_safety_multiplier``, both multiples of the
peers' raw share), so the sample was NEGATIVE.

The run-minority tier (``run_minor``) explains each run's clean observations as a
mixture of its modal length and another length, each convolved with the run-length
stutter profile of its own length from the peak's peer runs, and blocks a negative call
when the one-sided lower confidence bound of the minority share reaches
``phase_run_minor_min_share``. It never splits a peak or creates an event.

Also here: an insertion slot next to a run is recorded (insG_pos54
in unit J inserts a G right before a C run and was invisible to the site table).
"""

from __future__ import annotations

import dataclasses
import random
from pathlib import Path
from typing import Any

import pytest

from muc_one_span.config import apply_mutation
from muc_one_span.hybrid import run_minor, stutter
from muc_one_span.hybrid.engine import RUN_MINOR_BASIS, reconstruct_alleles
from muc_one_span.hybrid.known_events import KnownEventSites, known_event_sites
from muc_one_span.hybrid.lengths import fit_length_model
from muc_one_span.hybrid.phase_sites import features
from muc_one_span.hybrid.run_minor import run_minor_sites
from muc_one_span.hybrid.spans import ReadRecord, SpanRead, categorize_reads
from muc_one_span.settings import DEFAULT_SETTINGS, HybridSettings
from tests.unit.hybrid import run_minor_synth as rms
from tests.unit.hybrid import synth
from tests.unit.hybrid import test_single_event as base

S = DEFAULT_SETTINGS.hybrid
KNOWN = known_event_sites(synth.RD, S)
NEGATIVE = "NO_PATHOGENIC_VARIANT_DETECTED"
# Site-level tests: the tier's full read sample per allele peak and a minority at the
# upper end of the documented floors (docs/reference/limitations.md). End-to-end
# tests: the phase-sample depth per allele and a minority well above every floor.
SITE_DEPTH = S.phase_run_minor_max_reads
AF = 0.30
DEPTH = 2 * S.phase_max_site_reads
E2E_AF = 0.40
SEEDS = (0, 1)


def _event_peak(records: list[ReadRecord]) -> list[SpanRead]:
    """Members of the event allele's (longest) length peak."""
    spans = categorize_reads(records, base.ANCH, S).spanning
    model = fit_length_model(spans, S, base.ANCH)
    return max(model.peaks, key=lambda p: p.center_bp).members


def _table(
    members: list[SpanRead], s: HybridSettings
) -> tuple[list[dict[tuple[str, int], int]], list[str], dict[tuple[str, int], tuple[str, int]]]:
    """(clean run observations, strands, run meta) of the phase sample of ``members``."""
    sample = random.Random(s.seed).sample(members, min(len(members), s.phase_max_site_reads))
    clean: list[dict[tuple[str, int], int]] = []
    _feats, meta = features(synth.allele(rms.LONG), [m.seq for m in sample], s, clean=clean)
    return clean, [m.strand for m in sample], meta


def _sites(members: list[SpanRead], s: HybridSettings = S) -> list[dict[str, Any]]:
    clean, strands, meta = _table(members, s)
    return run_minor_sites(clean, strands, meta, s, KNOWN)


def _event_site() -> tuple[str, int]:
    return ("run", base._unit_run(synth.allele(rms.LONG), rms.EVENT_UNIT))


# --- the site-level test ---------------------------------------------------------------


@pytest.mark.parametrize("shape", sorted(rms.SHAPES))
def test_minority_run_is_found_above_its_expected_stutter(shape: str) -> None:
    members = _event_peak(rms.minority(shape, AF, SITE_DEPTH, SEEDS[0], "two_peak"))
    sites = _sites(members)
    assert sites and sites[0]["site"] == _event_site(), sites[:3]
    assert (sites[0]["major"], sites[0]["minor"]) == (7, 8)
    assert sites[0]["share_lower_bound"] >= S.phase_run_minor_min_share


@pytest.mark.parametrize("shape", sorted(rms.SHAPES))
def test_wild_type_stutter_is_expected(shape: str) -> None:
    """Every run stutters by its length and strand, poor reads twice as much: no site."""
    members = _event_peak(rms.minority(shape, 0.0, SITE_DEPTH, SEEDS[0], "two_peak"))
    assert _sites(members) == []


def test_scope_off_and_known_events() -> None:
    members = _event_peak(rms.minority("ont", AF, SITE_DEPTH, SEEDS[0], "two_peak"))
    off = dataclasses.replace(S, phase_run_minor_scope="off")
    assert _sites(members, off) == []
    known = dataclasses.replace(S, phase_run_minor_scope="known_events")
    assert [s["site"] for s in _sites(members, known)][:1] == [_event_site()]


def test_known_events_scope_tests_only_template_signatures() -> None:
    """With no dictionary signature (C7 -> C8 is dupC's) the known-event scope is silent."""
    members = _event_peak(rms.minority("ont", AF, SITE_DEPTH, SEEDS[0], "two_peak"))
    known = dataclasses.replace(S, phase_run_minor_scope="known_events")
    clean, strands, meta = _table(members, known)
    assert run_minor_sites(clean, strands, meta, known, KnownEventSites()) == []


def test_clean_observation_skips_a_changed_bounding_base() -> None:
    """``CCCCCC[A]A`` read as ``CCCCCCCA`` (a neighbouring substitution, the simulated
    HiFi systematic error): the site table sees a C7 run, the clean observation none."""
    cons = synth.allele(rms.ARTEFACT_WT)
    start = base._unit_run(cons, 0)
    end = start + 6
    read = cons[:end] + "C" + cons[end + 1 :]
    clean: list[dict[tuple[str, int], int]] = []
    (f,), _meta = features(cons, [read], S, clean=clean)
    assert f[("run", start)] == 7
    assert ("run", start) not in clean[0]
    inserted = cons[:end] + "C" + cons[end:]
    clean = []
    features(cons, [inserted], S, clean=clean)
    assert clean[0][("run", start)] == 7


# --- end to end ------------------------------------------------------------------------


@pytest.mark.parametrize("seed", SEEDS)
def test_two_peak_run_minority_is_inconclusive_and_located(tmp_path: Path, seed: int) -> None:
    summary, decision = base._run(tmp_path, rms.minority("hifi", E2E_AF, DEPTH, seed, "two_peak"))
    assert decision["state"] == "INCONCLUSIVE", decision["details"]
    assert RUN_MINOR_BASIS in summary["hybrid"]["split_bases"]
    assert summary["hybrid"]["selection_status"] == "unresolved_run_minor"
    text = f"unresolved heterozygous site at repeat {rms.EVENT_REPEAT} (run 7>8"
    assert any(text in d for d in decision["details"]), decision["details"]


def test_run_minority_tier_never_splits_or_creates_an_event(tmp_path: Path) -> None:
    records = rms.minority("ont", E2E_AF, DEPTH, SEEDS[0], "two_peak")
    result = reconstruct_alleles(
        base._fastq(tmp_path / "in.fastq", records), tmp_path, synth.RD, DEFAULT_SETTINGS
    )
    assert RUN_MINOR_BASIS in result.block["split_bases"]
    assert "allele_2" in result.alleles and "allele_3" not in result.alleles
    for name in ("allele_1", "allele_2"):
        assert synth.dupc() not in result.consensus_paths[name].read_text()
        allele = result.alleles[name]
        # Each allele is still phased by its own length peak; the sample-level
        # selection status every allele carries blocks the negative call.
        assert allele["independent_haplotype_evidence"] is True
        assert allele["phase_status"] == "phased"
        assert allele["selection_status"].startswith("unresolved")


@pytest.mark.parametrize("seed", SEEDS)
def test_single_peak_run_minority_is_never_negative(tmp_path: Path, seed: int) -> None:
    summary, decision = base._run(tmp_path, rms.minority("hifi", E2E_AF, DEPTH, seed, "one_peak"))
    assert decision["state"] != NEGATIVE, summary["hybrid"]["selection_detail"]


def test_shift_stutter_model_is_honoured() -> None:
    """With hp_stutter_model = "shift" the minor length's profile is the major length's
    peer profile moved by the length difference (the pre-15f model). HiFi-like stutter
    grows with run length, so the length-aware C8 profile differs from the shifted one."""
    members = _event_peak(rms.minority("hifi", AF, SITE_DEPTH, SEEDS[0], "two_peak"))
    shift_s = dataclasses.replace(S, hp_stutter_model="shift")
    clean, strands, meta = _table(members, shift_s)
    peers = run_minor._Peers(clean, strands, run_minor.clean_meta(clean, meta))
    site = _event_site()
    minor, major = run_minor._profiles(peers, site, 7, 8, "+", shift_s)
    assert minor == stutter.shift(major, 1)
    assert run_minor._profiles(peers, site, 7, 8, "+", S) != (minor, major)
    assert [x["site"] for x in run_minor_sites(clean, strands, meta, shift_s, KNOWN)][:1] == [site]


# --- insertion slots next to a run (insG_pos54 in unit J) ------------------------------

J_EVENT_UNIT = 10


def _j_alleles() -> tuple[str, str]:
    wild = ["X"] * J_EVENT_UNIT + ["J"] + ["X"] * (len(rms.LONG) - J_EVENT_UNIT - 1)
    mutated = apply_mutation(synth.RD.repeats["J"], synth.RD.mutations["insG_pos54"]["changes"])
    carrier = [*wild[:J_EVENT_UNIT], mutated, *wild[J_EVENT_UNIT + 1 :]]
    return synth.allele(wild), synth.allele(carrier)


def test_insertion_before_a_run_is_a_site() -> None:
    wild, carrier = _j_alleles()
    feats, _meta = features(wild, [wild, carrier], S)
    changed = {k for k in feats[0] if feats[0][k] != feats[1].get(k)}
    assert any(k[0] == "ins" and feats[1][k] == "G" for k in changed), changed


def test_run_lengthening_is_not_an_insertion_allele() -> None:
    """A base of the run itself inserted next to it lengthens the run (its run site)."""
    cons = synth.allele(rms.LONG)
    start = base._unit_run(cons, rms.EVENT_UNIT)
    longer = cons[:start] + "C" + cons[start:]
    feats, _meta = features(cons, [cons, longer], S)
    assert {k for k in feats[0] if feats[0][k] != feats[1].get(k)} == {("run", start)}


@pytest.mark.parametrize("seed", SEEDS)
def test_equal_length_ins_g_pos54_heterozygote_is_never_negative(tmp_path: Path, seed: int) -> None:
    """Both alleles have the same unit count; only the J unit's inserted G differs."""
    wild, carrier = _j_alleles()
    rng = random.Random(seed)
    half = S.phase_max_site_reads
    records = [
        rms.read(carrier if i < half else wild, "hifi", rng, f"j{i}") for i in range(2 * half)
    ]
    summary, decision = base._run(tmp_path, records)
    assert decision["state"] != NEGATIVE, summary["hybrid"]["selection_detail"]


# --- settings ----------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("phase_run_minor_scope", "some"),
        ("phase_run_minor_alpha", 0.0),
        ("phase_run_minor_alpha", 1.0),
        ("phase_run_minor_min_share", 0.0),
        ("phase_run_minor_min_share", 1.0),
    ],
)
def test_run_minor_settings_are_validated(key: str, value: object) -> None:
    with pytest.raises(ValueError, match=key):
        HybridSettings(**{key: value})  # type: ignore[arg-type]


def test_single_event_floor_below_het_af_min_names_both_keys() -> None:
    with pytest.raises(ValueError, match=r"phase_single_event_min_share.*het_af_min"):
        HybridSettings(het_af_min=0.45)
    assert HybridSettings(het_af_min=0.45, phase_single_event_min_share=0.45).het_af_min == 0.45


def test_run_minor_compares_unrounded_bounds_against_in_run_candidates(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A lower raw CLEAN bound (0.2002) must not overwrite a higher IN_RUN bound (0.2004)."""
    site = ("run", 10)
    meta = {site: ("C", 7)}
    clean = [{site: 7}] * 40 + [{site: 8}] * 10
    impure = [{} for _ in range(50)]
    strands = ["+"] * 50
    s = dataclasses.replace(S, phase_run_minor_scope="all", phase_run_minor_min_share=0.2)
    in_run_entry = run_minor._entry(site, 7, 6, (10, 50), (0.25, 0.2004), run_minor.IN_RUN)
    monkeypatch.setattr(run_minor, "_in_run_sites", lambda *a, **kw: {site: (0.2004, in_run_entry)})
    monkeypatch.setattr(run_minor, "_test", lambda *a, **kw: (0.25, 0.2002))
    got = run_minor_sites(clean, strands, meta, s, KNOWN, impure=impure)
    assert len(got) == 1 and got[0]["observation"] == run_minor.IN_RUN

    monkeypatch.setattr(run_minor, "_test", lambda *a, **kw: (0.25, 0.2008))
    got_better = run_minor_sites(clean, strands, meta, s, KNOWN, impure=impure)
    assert len(got_better) == 1 and got_better[0]["observation"] == run_minor.CLEAN


def test_unmeasured_long_run_beyond_measured_peers_is_not_extrapolated_falsely() -> None:
    """Pure benign C10 run (> max_measured C7 + 1) suppresses unmodelable shortening stutter
    without blinding lengthening C10->C11 pathogenic minorities."""
    peers_c7 = {("run", 10 + i * 60): ("C", 7) for i in range(4)}
    target = ("run", 300)
    meta = {**peers_c7, target: ("C", 10)}
    # 120 reads per strand -> 4 * 120 = 480 >= hp_stutter_min_class_reads (200) for C7 peers.
    clean = []
    strands = []
    for idx in range(240):
        row = dict.fromkeys(peers_c7, 7)
        # Pure C10: broad deletion stutter (9: 25%) and modest +1 stutter (11: 5%).
        row[target] = 10 if idx % 20 < 14 else (9 if idx % 20 < 19 else 11)
        clean.append(row)
        strands.append("+" if idx % 2 == 0 else "-")
    assert run_minor_sites(clean, strands, meta, S, KNOWN) == []

    # 82% C10 + 18% pathogenic insCCCC (C11) MUST be caught (never blinded).
    clean_mut = []
    for idx in range(240):
        row = dict.fromkeys(peers_c7, 7)
        row[target] = 11 if idx % 100 < 18 else (9 if idx % 20 == 19 else 10)
        clean_mut.append(row)
    got_c11 = run_minor_sites(clean_mut, strands, meta, S, KNOWN)
    assert len(got_c11) == 1 and got_c11[0]["site"] == target and got_c11[0]["minor"] == 11


@pytest.mark.parametrize(("major_len", "minor_len"), [(7, 8), (6, 7)])
def test_run_minor_catches_canonical_pathogenic_minorities_when_max_measured_is_c4(
    major_len: int, minor_len: int
) -> None:
    """Low-X alleles whose only >=200-read peer class is C4 must still catch C7->C8 and C6->C7."""
    peers_c4 = {("run", 10 + i * 60): ("C", 4) for i in range(6)}
    target = ("run", 500)
    meta = {**peers_c4, target: ("C", major_len)}
    clean = []
    strands = []
    for idx in range(180):
        row = dict.fromkeys(peers_c4, 4)
        row[target] = minor_len if idx % 100 < 18 else major_len
        clean.append(row)
        strands.append("+" if idx % 2 == 0 else "-")
    got = run_minor_sites(clean, strands, meta, S, KNOWN)
    assert len(got) == 1 and got[0]["site"] == target and got[0]["minor"] == minor_len


@pytest.mark.parametrize("noisy_strand", ["+", "-"])
def test_cleaner_strand_long_major_resolves_asymmetric_stutter_on_both_strands(
    noisy_strand: str,
) -> None:
    """Round 3 #4: active +/- cleaner-strand branches of _cleaner_strand_long_major (L404/L406)."""
    peers_c7 = {("run", 10 + i * 60): ("C", 7) for i in range(4)}
    target = ("run", 300)
    meta = {**peers_c7, target: ("C", 10)}
    clean_wt, clean_mut, strands = [], [], []
    for idx in range(240):
        strand = "+" if idx % 2 == 0 else "-"
        s_idx = idx // 2  # 0..119 per strand
        noisy = strand == noisy_strand
        # C7 peers: noisy strand 55% pure vs cleaner strand 95% pure (purity diff 0.40 >= 0.10).
        peer_len = 6 if (noisy and s_idx % 20 < 9) or (not noisy and s_idx % 20 == 0) else 7
        row_wt = dict.fromkeys(peers_c7, peer_len)
        # Pure C10: noisy strand 85% C9 pulls pooled mode to C9 (>8); cleaner strand median stays C10.
        row_wt[target] = 9 if (noisy and s_idx < 102) or (not noisy and s_idx < 24) else 10
        clean_wt.append(row_wt)

        # 82% C10 + 18% C11 (insCCCC): pooled mode stays C9, cleaner median is C10, C11 detected.
        row_mut = dict.fromkeys(peers_c7, peer_len)
        if s_idx < 22:
            row_mut[target] = 11
        elif (noisy and s_idx < 100) or (not noisy and s_idx < 46):
            row_mut[target] = 9
        else:
            row_mut[target] = 10
        clean_mut.append(row_mut)
        strands.append(strand)

    assert run_minor_sites(clean_wt, strands, meta, S, KNOWN) == []
    got = run_minor_sites(clean_mut, strands, meta, S, KNOWN)
    assert len(got) == 1 and got[0]["site"] == target
    assert (got[0]["major"], got[0]["minor"]) == (10, 11)
