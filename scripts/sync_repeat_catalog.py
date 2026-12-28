#!/usr/bin/env python3
"""Validate and synchronize the MUC1 repeat catalog against sibling MucOneUp config.json."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

CANONICAL_DICTIONARY_SHA256 = "dbaef73f44cef583b8281953a8ce03d3075c00ccfc5bf13cc412136c5c86a9da"
EXPECTED_REPEAT_COUNT = 36
EXPECTED_MUTATION_COUNT = 16
EXPECTED_REPEAT_LENGTH_BP = 60
EXON2_3P_LEN_BP = 324
MUC1FS_PTC_OFFSET_BP = 92
MUC1FS_TAIL_AA = "SFYSGAQRHLCQGYHNPSQQEHSILNSQPPL"
MUC1FS_CANONICAL_X_AA = "SPRCHLGPGHQAGPGLHRPP"


def build_shared_payload(
    repeats: dict[str, str],
    flanking_hg38: dict[str, str],
    mutations: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Build the canonical cross-repo parity payload shared with MucOneUp."""

    def _norm_change(change: dict[str, Any]) -> dict[str, Any]:
        normalized: dict[str, Any] = {
            "type": change["type"],
            "start": int(change["start"]),
            "end": int(change["end"]),
        }
        if change.get("sequence"):
            normalized["sequence"] = str(change["sequence"])
        return normalized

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


def canonical_sha256(payload: dict[str, Any]) -> str:
    """Return the canonical SHA-256 hex digest of a parity payload."""
    serialized = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(serialized.encode("utf-8")).hexdigest()


def discover_muconeup_config(
    explicit: Path | None,
    *,
    repo_root: Path | None = None,
) -> Path | None:
    """Locate MucOneUp config.json from explicit flag, env var, or sibling checkouts."""
    if explicit is not None:
        if not explicit.is_file():
            raise FileNotFoundError(f"MucOneUp config not found: {explicit}")
        return explicit
    root = repo_root or Path(__file__).resolve().parents[1]
    candidates: list[Path] = []
    env_repo = os.environ.get("MUCONEUP_REPO")
    if env_repo:
        candidates.append(Path(env_repo) / "config.json")
    candidates.extend(
        [
            Path.cwd().parent / "MucOneUp" / "config.json",
            root.parent / "MucOneUp" / "config.json",
            root.parent.parent / "vntyper-org" / "MucOneUp" / "config.json",
        ]
    )
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def validate_catalog(
    repeats: dict[str, str],
    flanking_hg38: dict[str, str],
    mutations: dict[str, dict[str, Any]],
) -> tuple[dict[str, Any], str]:
    """Validate 36 repeats, 16 non-synthetic mutations, Exon-2 flanks, and SHA-256."""
    if len(repeats) != EXPECTED_REPEAT_COUNT:
        raise ValueError(f"Expected {EXPECTED_REPEAT_COUNT} repeats, found {len(repeats)}")
    if len(set(repeats.values())) != EXPECTED_REPEAT_COUNT:
        raise ValueError("Repeat sequences must be unique")
    for rid, seq in repeats.items():
        if len(seq) != EXPECTED_REPEAT_LENGTH_BP or not set(seq) <= set("ACGT"):
            raise ValueError(f"Invalid repeat {rid!r}: expected 60 bp ACGT")

    real_mutations = {
        name: m for name, m in mutations.items() if m.get("type", "real") != "synthetic"
    }
    if len(real_mutations) != EXPECTED_MUTATION_COUNT:
        raise ValueError(
            f"Expected {EXPECTED_MUTATION_COUNT} non-synthetic mutations, found {len(real_mutations)}"
        )
    if "insG_pos58" in real_mutations:
        raise ValueError("Obsolete mutation alias insG_pos58 must not be present")
    for name, mdef in real_mutations.items():
        for rid in mdef.get("allowed_repeats", []):
            if rid not in repeats:
                raise ValueError(f"Mutation {name!r} references unknown repeat {rid!r}")

    left = flanking_hg38.get("left", "")
    right = flanking_hg38.get("right", "")
    vntr_region = flanking_hg38.get("vntr_region", "")
    if not left or not set(left) <= set("ACGT"):
        raise ValueError("flanking_hg38.left must be nonempty ACGT")
    if not right or not set(right) <= set("ACGT"):
        raise ValueError("flanking_hg38.right must be nonempty ACGT")
    if not vntr_region:
        raise ValueError("flanking_hg38.vntr_region must be nonempty")
    if not left[9396:9454].startswith("ATG"):
        raise ValueError("Exon-1 start ATG invariant failed in flanking_hg38.left")
    if left[9954:9956] != "AG":
        raise ValueError("Exon-2 splice acceptor AG invariant failed in flanking_hg38.left")
    if not right[:EXON2_3P_LEN_BP].endswith("GAAATG"):
        raise ValueError("Exon-2 3' boundary GAAATG invariant failed in flanking_hg38.right")
    if right[EXON2_3P_LEN_BP : EXON2_3P_LEN_BP + 6] != "GTGAGT":
        raise ValueError("Exon-2 splice donor GTGAGT invariant failed in flanking_hg38.right")

    payload = build_shared_payload(repeats, flanking_hg38, real_mutations)
    digest = canonical_sha256(payload)
    if digest != CANONICAL_DICTIONARY_SHA256:
        raise ValueError(
            f"Canonical dictionary SHA-256 mismatch: got {digest}, "
            f"expected {CANONICAL_DICTIONARY_SHA256}"
        )
    return payload, digest


def _sync_from_muconeup(
    repeats_path: Path,
    span_data: dict[str, Any],
    up_data: dict[str, Any],
) -> None:
    """Update repeats.json in place from MucOneUp config.json while preserving local metadata."""
    updated = dict(span_data)
    updated["repeats"] = up_data["repeats"]
    updated["flanking_hg38"] = {
        "left": up_data["constants"]["hg38"]["left"],
        "right": up_data["constants"]["hg38"]["right"],
        "vntr_region": up_data["constants"]["hg38"]["vntr_region"],
    }
    updated["mutations"] = {
        name: mdef
        for name, mdef in up_data["mutations"].items()
        if mdef.get("type", "real") != "synthetic"
    }
    repeats_path.write_text(json.dumps(updated, indent=2) + "\n", encoding="utf-8")


def parser() -> argparse.ArgumentParser:
    """Build argument parser for repeat catalog parity checking and syncing."""
    arg_parser = argparse.ArgumentParser(description=__doc__)
    arg_parser.add_argument(
        "--check",
        action="store_true",
        help="Verify standalone catalog invariants and sibling parity without writing files.",
    )
    arg_parser.add_argument(
        "--muconeup-config",
        type=Path,
        default=None,
        help="Optional path to sibling MucOneUp config.json.",
    )
    return arg_parser


def main(argv: Sequence[str] | None = None) -> int:
    """Validate bundled repeats.json and check/sync parity with MucOneUp config.json."""
    args = parser().parse_args(argv)
    repo_root = Path(__file__).resolve().parents[1]
    repeats_path = repo_root / "src" / "muc_one_span" / "data" / "repeats" / "repeats.json"
    if not repeats_path.is_file():
        print(f"Error: bundled repeats catalog not found: {repeats_path}", file=sys.stderr)
        return 1

    try:
        span_data = json.loads(repeats_path.read_text(encoding="utf-8"))
        span_payload, span_digest = validate_catalog(
            span_data["repeats"], span_data["flanking_hg38"], span_data["mutations"]
        )
        config_path = discover_muconeup_config(args.muconeup_config, repo_root=repo_root)
        if config_path is None:
            print(
                f"Standalone catalog OK ({EXPECTED_REPEAT_COUNT} repeats, "
                f"{EXPECTED_MUTATION_COUNT} mutations, Exon-2 flanking_hg38, "
                f"sha256={span_digest}); sibling MucOneUp config.json not found."
            )
            return 0

        up_data = json.loads(config_path.read_text(encoding="utf-8"))
        up_flanks = up_data["constants"]["hg38"]
        up_payload, up_digest = validate_catalog(
            up_data["repeats"], up_flanks, up_data["mutations"]
        )
        if span_payload != up_payload:
            if args.check:
                raise ValueError(f"Parity drift between {repeats_path} and {config_path}")
            _sync_from_muconeup(repeats_path, span_data, up_data)
            print(f"Synchronized {repeats_path} from {config_path} (sha256={up_digest}).")
            return 0

        print(
            f"Catalog parity OK ({EXPECTED_REPEAT_COUNT} repeats, "
            f"{EXPECTED_MUTATION_COUNT} mutations, Exon-2 constants.hg38/flanking_hg38, "
            f"sha256={span_digest}) against {config_path}."
        )
        return 0
    except (OSError, KeyError, TypeError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
