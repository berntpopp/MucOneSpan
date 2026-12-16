"""Cross-repo dictionary parity & biological invariants (MucOneSpan <-> MucOneUp).

Mode 1 (always runs in CI): verifies the pinned canonical SHA-256 digest of the
reconciled repeat/flank/mutation/exon-2 contract plus biological, bijection,
sequence-law and Exon-2 reading-frame PTC invariants.

Mode 2 (runs automatically when a sibling MucOneUp checkout is present via
``$MUCONEUP_REPO`` or ``../MucOneUp``): loads both live JSONs and asserts exact
payload identity, skipping cleanly in single-repo CI environments.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any

import pytest

from muc_one_span.config import apply_mutation, load_repeat_dictionary

CANONICAL_DICTIONARY_SHA256 = "dbaef73f44cef583b8281953a8ce03d3075c00ccfc5bf13cc412136c5c86a9da"
EXON2_3P_LEN_BP = 324
MUC1FS_PTC_OFFSET_BP = 92
MUC1FS_TAIL_AA = "SFYSGAQRHLCQGYHNPSQQEHSILNSQPPL"
MUC1FS_CANONICAL_X_AA = "SPRCHLGPGHQAGPGLHRPP"

_CODON_TABLE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}


def build_shared_payload(
    repeats: dict[str, str],
    flanking_hg38: dict[str, str],
    mutations: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Build the canonical cross-repo parity payload (shared with MucOneUp)."""

    def _norm_change(ch: dict[str, Any]) -> dict[str, Any]:
        out: dict[str, Any] = {
            "type": ch["type"],
            "start": int(ch["start"]),
            "end": int(ch["end"]),
        }
        if ch.get("sequence"):
            out["sequence"] = str(ch["sequence"])
        return out

    shared_muts = {
        name: {
            "type": m.get("type", "real"),
            "allowed_repeats": sorted(m["allowed_repeats"]),
            "changes": [_norm_change(c) for c in m["changes"]],
        }
        for name, m in sorted(mutations.items())
        if m.get("type", "real") != "synthetic"
    }
    return {
        "schema_version": 1,
        "repeats": dict(sorted(repeats.items())),
        "flanking_hg38": {
            "left": flanking_hg38["left"],
            "right": flanking_hg38["right"],
            "vntr_region": flanking_hg38["vntr_region"],
        },
        "exon2_frame_contract": {
            "vntr_start_frame": 0,
            "exon2_3p_length_bp": EXON2_3P_LEN_BP,
            "muc1fs_ptc_offset_post_vntr_bp": MUC1FS_PTC_OFFSET_BP,
            "muc1fs_ptc_codon": "TGA",
            "muc1fs_post_vntr_tail_aa": MUC1FS_TAIL_AA,
            "muc1fs_canonical_x_repeat_aa": MUC1FS_CANONICAL_X_AA,
        },
        "mutations": shared_muts,
    }


def _translate_to_stop(dna: str) -> tuple[str, int | None]:
    aa: list[str] = []
    for i in range(0, len(dna) - 2, 3):
        res = _CODON_TABLE[dna[i : i + 3]]
        if res == "*":
            return "".join(aa), i // 3
        aa.append(res)
    return "".join(aa), None


def _local_payload() -> dict[str, Any]:
    path = (
        Path(__file__).resolve().parents[2]
        / "src"
        / "muc_one_span"
        / "data"
        / "repeats"
        / "repeats.json"
    )
    data = json.loads(path.read_text(encoding="utf-8"))
    return build_shared_payload(data["repeats"], data["flanking_hg38"], data["mutations"])


def test_canonical_dictionary_sha256_matches_pinned_digest() -> None:
    payload = _local_payload()
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    assert digest == CANONICAL_DICTIONARY_SHA256, (
        f"Canonical MUC1 dictionary drift detected: got {digest}, expected "
        f"{CANONICAL_DICTIONARY_SHA256}. Update BOTH MucOneSpan repeats.json and "
        "MucOneUp config.json together."
    )


def test_repeat_catalog_invariants() -> None:
    rd = load_repeat_dictionary()
    assert len(rd.repeats) == 36
    assert len(set(rd.repeats.values())) == 36
    for rid, seq in rd.repeats.items():
        assert len(seq) == 60, rid
        assert set(seq) <= set("ACGT"), rid
    # Literature-verified alignments against Wenzel 2018 & Vrbacka 2025/2026 (pristanna/muc1repeats)
    assert rd.repeats["L"][48] == "G"
    assert rd.repeats["R"][19] == "C"
    assert rd.repeats["S"][17] == "G"
    assert "aH" in rd.repeats and "bJ" in rd.repeats


def test_mutated_template_bijection_and_zero_collisions() -> None:
    rd = load_repeat_dictionary()
    assert "insG_pos58" not in rd.mutations
    seen: dict[str, tuple[str, str]] = {}
    for name, mdef in rd.mutations.items():
        for rid in mdef["allowed_repeats"]:
            assert rid in rd.repeats, (name, rid)
            mut_seq = apply_mutation(rd.repeats[rid], mdef["changes"])
            assert mut_seq not in rd.seq_to_id, f"{rid}:{name} collides with WT repeat"
            assert mut_seq not in seen, f"{rid}:{name} collides with {seen[mut_seq]}"
            seen[mut_seq] = (rid, name)
    assert len(seen) == 57
    assert len(rd.mutated_sequences) == 57


def test_dupc_allowed_repeats_follow_terminal_7c_tract_law() -> None:
    rd = load_repeat_dictionary()
    expected = {
        rid
        for rid, seq in rd.repeats.items()
        if seq[51] == "G" and seq[52:59] == "CCCCCCC" and seq[59] != "C"
    }
    assert len(expected) == 12
    assert set(rd.mutations["dupC"]["allowed_repeats"]) == expected


def test_reading_frame_and_exon2_ptc_invariants() -> None:
    rd = load_repeat_dictionary()
    right = rd.flanking_right
    left = rd.flanking_left

    # Exon 1 / Exon 2 splice-boundary invariants
    assert left[9396:9454].startswith("ATG")
    assert left[9954:9956] == "AG"
    assert right[:EXON2_3P_LEN_BP].endswith("GAAATG")
    assert right[EXON2_3P_LEN_BP : EXON2_3P_LEN_BP + 6] == "GTGAGT"

    suffix = "".join(rd.repeats[r] for r in ("X", "X", "6", "7", "8", "9"))
    real_count = 0
    benign_count = 0
    for name, mdef in rd.mutations.items():
        mtype = mdef.get("type", "real")
        for rid in mdef["allowed_repeats"]:
            mut_seq = apply_mutation(rd.repeats[rid], mdef["changes"])
            delta = len(mut_seq) - 60
            vntr = rd.repeats["X"] + mut_seq + suffix
            prot, stop_idx = _translate_to_stop(vntr + right[:EXON2_3P_LEN_BP])
            if mtype == "real":
                real_count += 1
                assert delta % 3 == 1, (name, rid, delta)
                assert stop_idx is not None, (name, rid)
                assert (stop_idx * 3) - len(vntr) == MUC1FS_PTC_OFFSET_BP, (name, rid)
                assert prot.endswith(MUC1FS_TAIL_AA), (name, rid)
            elif mtype == "benign_inframe":
                benign_count += 1
                assert delta % 3 == 0, (name, rid, delta)
                assert stop_idx is None, (name, rid)
            else:
                pytest.fail(f"unexpected mutation type {mtype!r} for {name}")
    assert real_count == 53
    assert benign_count == 4


def test_live_sibling_muconeup_dictionary_parity() -> None:
    env_repo = os.environ.get("MUCONEUP_REPO")
    sibling = (
        Path(env_repo) if env_repo else Path(__file__).resolve().parents[2].parent / "MucOneUp"
    )
    config_path = sibling / "config.json"
    if not config_path.is_file():
        pytest.skip("sibling MucOneUp repo not checked out; standalone canonical SHA-256 verified")
    up_data = json.loads(config_path.read_text(encoding="utf-8"))
    sibling_payload = build_shared_payload(
        up_data["repeats"],
        up_data["constants"]["hg38"],
        up_data["mutations"],
    )
    local_payload = _local_payload()
    assert local_payload == sibling_payload
