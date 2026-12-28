"""S5/S6 edit-distance competition against ladder-flanked allele drafts."""

from __future__ import annotations

from muc_one_span.hybrid.align import rc
from muc_one_span.hybrid.assign import (
    OFF_TARGET,
    UNDECIDED,
    assign_read,
    assign_reads,
    hybrid_references,
)
from muc_one_span.hybrid.spans import ReadRecord
from muc_one_span.settings import HybridSettings
from tests.unit.hybrid import synth

# S = HybridSettings() supplies margin/max_error_rate/flank_bp everywhere below, so no
# assign tunable is duplicated as a bare literal in this test module (owner directive:
# fully config-driven, no magic numbers).
S = HybridSettings()
UNIT = synth.RD.repeat_length_bp  # the bundled dictionary's repeat-unit length (60 bp)
A = ["X"] * 10 + ["A", "A", "B"] + ["X"] * 20 + ["G", "A", "B"] + ["X"] * 10
B = ["X"] * 10 + ["A", "A", "B"] + ["X"] * 21 + ["G", "A", "B"] + ["X"] * 10  # one unit longer
REFS = hybrid_references(
    {"allele_1": synth.allele(A), "allele_2": synth.allele(B)}, synth.RD, S.assign_flank_bp
)
TRACT_START = (5 + 13) * UNIT  # pre-repeats 5, then 10 X, then A A B
TRACT_END_B = (5 + 13 + 21) * UNIT  # the 21-X tract in B


def test_fragments_spanning_the_difference_are_assigned_correctly() -> None:
    wrong = decided = 0
    for truth, inner in (("allele_1", A), ("allele_2", B)):
        seq = synth.allele(inner)
        for i, start in enumerate(range(TRACT_START - 400, TRACT_START - 100, 20)):
            piece = seq[start : TRACT_END_B + 400]
            frag = synth.reads(piece, 1, err=0.02, seed=100 + i, flank_bp=0)[0].seq
            got = assign_read(
                rc(frag) if i % 2 else frag, REFS, S.assign_margin, S.assign_max_error_rate
            )
            decided += got.allele is not None
            wrong += got.allele not in (None, truth)
    assert wrong == 0 and decided == 30


def test_fragment_inside_shared_tract_is_undecided() -> None:
    frag = synth.allele(A)[TRACT_START : TRACT_START + 15 * UNIT]
    got = assign_read(frag, REFS, S.assign_margin, S.assign_max_error_rate)
    assert got.allele is None


def test_off_target_read_is_not_assigned() -> None:
    reads = [ReadRecord("junk", "ACGT" * 400, "5" * 1600)]
    out = assign_reads(reads, REFS, S)
    assert len(out[OFF_TARGET]) == 1 and not out["allele_1"] and not out["allele_2"]


def test_read_names_are_collected_under_the_same_keys() -> None:
    reads = [
        ReadRecord("junk", "ACGT" * 400, "5" * 1600),
        ReadRecord("frag", synth.allele(A)[600:2400], "5" * 1800),
    ]
    names: dict[str, list[str]] = {}
    out = assign_reads(reads, REFS, S, names)
    assert names[OFF_TARGET] == ["junk"]
    assigned = [k for k in REFS if out[k]] + ([UNDECIDED] if out[UNDECIDED] else [])
    assert [n for k in assigned for n in names[k]] == ["frag"]


def test_single_reference_assigns_on_target_and_guards_off_target() -> None:
    single = {"allele_1": REFS["allele_1"]}
    frag = synth.allele(A)[600:2400]
    assert assign_read(frag, single, S.assign_margin, S.assign_max_error_rate).allele == "allele_1"
    off = assign_read("ACGT" * 400, single, S.assign_margin, S.assign_max_error_rate)
    assert off.allele == OFF_TARGET


def test_short_reads_are_ignored() -> None:
    out = assign_reads([ReadRecord("s", synth.allele(A)[:500], "5" * 500)], REFS, S)
    assert sum(len(v) for v in out.values()) == 0


def test_trim_to_draft_drops_ladder_flanks() -> None:
    from muc_one_span.hybrid.assign import trim_to_draft

    flank_bp = S.assign_flank_bp
    draft = synth.allele(A)
    ref = REFS["allele_1"]
    read = ref[flank_bp - 200 : flank_bp + 1200]  # 200 bp flank + 1200 bp of the draft
    assert trim_to_draft(read, ref, flank_bp, len(draft)) == draft[:1200]
    assert trim_to_draft(ref[:400], ref, flank_bp, len(draft)) == ""


def test_short_custom_flanks_trim_without_coordinate_shift() -> None:
    from dataclasses import replace

    import pytest

    from muc_one_span.hybrid.assign import actual_left_flank_bp, trim_to_draft

    short_rd = replace(
        synth.RD,
        flanking_left=synth.RD.flanking_left[-120:],
        flanking_right=synth.RD.flanking_right[:120],
    )
    draft = synth.allele(A)
    refs = hybrid_references({"allele_1": draft}, short_rd, S.assign_flank_bp)
    left_bp = actual_left_flank_bp(short_rd, S.assign_flank_bp)
    assert left_bp == 120
    ref = refs["allele_1"]
    read = ref[left_bp - 80 : left_bp + 900]
    assert trim_to_draft(read, ref, left_bp, len(draft)) == draft[:900]
    with pytest.raises(ValueError, match="invalid draft slice"):
        trim_to_draft(read, ref, S.assign_flank_bp, len(draft))


def test_assign_read_length_prefilter_skips_edlib_and_matches_off_target() -> None:
    from unittest.mock import patch

    cap_extra = 2000
    too_long = "ACGT" * ((max(len(r) for r in REFS.values()) + cap_extra) // 4)
    with patch("muc_one_span.hybrid.assign.edit_distance_infix") as ed:
        got = assign_read(too_long, REFS, S.assign_margin, S.assign_max_error_rate)
    ed.assert_not_called()
    assert got.allele == OFF_TARGET


def test_assign_reads_dedup_and_threaded_preserve_exact_order() -> None:
    from unittest.mock import patch

    from muc_one_span.hybrid import assign as assign_mod

    seq_a = synth.allele(A)
    seq_b = synth.allele(B)
    reads: list[ReadRecord] = []
    for i in range(45):
        piece_a = seq_a[TRACT_START - 300 + i : TRACT_END_B + 300]
        piece_b = seq_b[TRACT_START - 300 + i : TRACT_END_B + 300]
        reads.append(ReadRecord(f"a_{i}", piece_a, "5" * len(piece_a)))
        reads.append(ReadRecord(f"b_{i}", rc(piece_b), "5" * len(piece_b)))
    # Add duplicates, undecided, off-target, and below-min_fragment_bp reads.
    reads.extend(
        [
            ReadRecord("a_dup", reads[0].seq, reads[0].qual),
            ReadRecord("undec", seq_a[TRACT_START : TRACT_START + 15 * UNIT], "5" * (15 * UNIT)),
            ReadRecord("junk", "ACGT" * 400, "5" * 1600),
            ReadRecord("short", seq_a[:500], "5" * 500),
        ]
    )
    names_1: dict[str, list[str]] = {}
    names_4: dict[str, list[str]] = {}
    out_1 = assign_reads(reads, REFS, S, names_1, threads=1)
    out_4 = assign_reads(reads, REFS, S, names_4, threads=4)
    assert out_4 == out_1
    assert names_4 == names_1

    # Duplicate sequence must be aligned only once.
    dup_reads = [reads[0], ReadRecord("dup_copy", reads[0].seq, reads[0].qual)]
    with patch.object(assign_mod, "assign_read", wraps=assign_mod.assign_read) as spy:
        dup_names: dict[str, list[str]] = {}
        dup_out = assign_reads(dup_reads, REFS, S, dup_names, threads=1)
    assert spy.call_count == 1
    assert dup_names["allele_1"] == ["a_0", "dup_copy"]
    assert len(dup_out["allele_1"]) == 2


def test_trim_reads_to_draft_threaded_matches_single_thread() -> None:
    from muc_one_span.hybrid.assign import trim_reads_to_draft, trim_to_draft

    flank_bp = S.assign_flank_bp
    draft = synth.allele(A)
    ref = REFS["allele_1"]
    batch = [ref[flank_bp - 150 + i * 5 : flank_bp + 900 + i * 5] for i in range(24)]
    batch.append(batch[0])  # duplicate
    expected = [trim_to_draft(r, ref, flank_bp, len(draft)) for r in batch]
    assert trim_reads_to_draft(batch, ref, flank_bp, len(draft), threads=1) == expected
    assert trim_reads_to_draft(batch, ref, flank_bp, len(draft), threads=4) == expected
