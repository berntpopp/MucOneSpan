"""Explicitly versioned clinical truth hydration, schema validation, and sequence comparison."""

from __future__ import annotations

import hashlib
import json
import urllib.request
from copy import deepcopy
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

from muc_one_span.clinical_provenance import object_hash, write_json
from muc_one_span.evaluation.matching import match_alleles
from muc_one_span.evaluation.models import PredictedAllele, TruthHaplotype
from muc_one_span.evaluation.scoring import _recoverable_prediction_indices

Json = dict[str, Any]
ARMS = ("primary_amplicon", "secondary_wgs")


def _text(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be a nonempty string")
    return value


def _list(value: Any, field: str) -> list[Any]:
    if not isinstance(value, list):
        raise ValueError(f"{field} must be a list")
    return value


def _references(value: Any, sources: Json, field: str, *, independent: bool = False) -> None:
    refs = _list(value, field)
    if not refs or any(not isinstance(ref, str) or ref not in sources for ref in refs):
        raise ValueError(f"{field} needs known source IDs")
    if independent and not any(sources[ref]["independent"] for ref in refs):
        raise ValueError(f"{field} needs independent evidence")


def _object(value: Any, field: str) -> Json:
    if not isinstance(value, dict):
        raise ValueError(f"{field} must be an object")
    try:
        json.dumps(value, allow_nan=False)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{field} must contain finite JSON values") from exc
    return value


def _inventory_runs(inventory: Json) -> Json:
    _object(inventory, "inventory")
    if inventory.get("schema_version") != 1:
        raise ValueError("unsupported inventory schema_version")
    runs: Json = {}
    for run in _list(inventory.get("runs"), "inventory runs"):
        _object(run, "inventory run")
        accession = _text(run.get("run_accession"), "run_accession")
        if accession in runs:
            raise ValueError(f"duplicate inventory run: {accession}")
        if run.get("arm") not in (*ARMS, "excluded"):
            raise ValueError(f"unsupported inventory arm: {accession}")
        runs[accession] = run
    return runs


def _category(event: Json) -> str:
    return str(
        event.get(
            "evidence_category",
            "independent_confirmation"
            if event.get("status") in ("present", "absent")
            else "unknown",
        )
    )


def _dna(sequence: Any, *, ambiguous: bool = False) -> bool:
    alphabet = "ACGTRYSWKMBDHVN" if ambiguous else "ACGT"
    return isinstance(sequence, str) and bool(sequence) and set(sequence.upper()) <= set(alphabet)


def _normalize_sequence(sequence: str, anchors: Json | None) -> tuple[str, list[int]]:
    """Select a prespecified, unique, forward interval including both full anchors.

    No approximate matching is allowed. Missing, repeated or reversed anchors
    remain uncomparable rather than allowing convenient crop coordinates.
    """
    value = sequence.upper()
    if anchors is None:
        return value, [0, len(value)]
    positions = []
    for side in ("left", "right"):
        anchor = anchors[side].upper()
        start = value.find(anchor)
        if start < 0 or value.find(anchor, start + 1) >= 0:
            raise ValueError("boundary anchors must occur exactly once (unique exact match)")
        positions.append(start)
    start, right = positions
    if right < start + len(anchors["left"]):
        raise ValueError("boundary anchors overlap or have reversed order")
    end = right + len(anchors["right"])
    return value[start:end], [start, end]


def _sequence_truth(sequence: Any, sources: Json) -> None:
    if sequence is None:
        return
    if not isinstance(sequence, dict):
        raise ValueError("sequence_truth must be an object or null")
    for field in ("version", "coordinates", "boundaries"):
        _text(sequence.get(field), f"sequence {field}")
    _references(sequence.get("source_ids"), sources, "sequence source_ids", independent=True)
    if sequence.get("orientation") != "forward":
        raise ValueError("sequence orientation must be explicitly normalized to forward")
    if sequence.get("normalization") != "uppercase_allele_order":
        raise ValueError("unsupported sequence normalization")
    sequences = _list(sequence.get("sequences"), "sequence sequences")
    if not sequences or any(not _dna(item) for item in sequences):
        raise ValueError("sequence truth needs nonempty DNA sequences")
    hashes = [hashlib.sha256(item.upper().encode("ascii")).hexdigest() for item in sequences]
    if sequence.get("sha256") != hashes:
        raise ValueError("sequence checksum mismatch")
    anchors = sequence.get("boundary_anchors")
    if anchors is not None:
        _object(anchors, "boundary_anchors")
        _references(anchors.get("source_ids"), sources, "anchor source_ids", independent=True)
        if any(not _dna(anchors.get(side)) for side in ("left", "right")):
            raise ValueError("boundary anchors must be nonempty DNA")
        for item in sequences:
            _normalize_sequence(item, anchors)


def _sequence_comparison(
    sequence: Json | None, record: Json | None, validated: bool, callable_run: bool
) -> Json:
    result: Json = {
        "sequence_equal": None,
        "literal_sequence_equal": None,
        "sequence_length_equal": None,
        "sequence_length_error_bp": None,
        "sequence_assignments": None,
        "sequence_edit_distance": None,
        "literal_exact_alleles": None,
        "independent_exact_alleles": None,
        "sequence_intervals": None,
        "sequence_comparison_reason": "no independent sequence truth",
    }
    if sequence is None:
        return result
    result["sequence_comparison_reason"] = "run lacks validated completed artifacts"
    if record is None or not validated:
        return result
    predictions = record.get("sequences")
    result["sequence_comparison_reason"] = "missing sequence observations"
    if not isinstance(predictions, list) or not all(
        _dna(item, ambiguous=True) for item in predictions
    ):
        return result
    try:
        normalized = [
            _normalize_sequence(item, sequence.get("boundary_anchors")) for item in predictions
        ]
        expected = [
            _normalize_sequence(item, sequence.get("boundary_anchors"))[0]
            for item in sequence["sequences"]
        ]
    except ValueError as exc:
        result["sequence_comparison_reason"] = str(exc)
        return result
    values = [item[0] for item in normalized]
    flags = record.get("sequence_independent", [])
    sources = record.get("sequence_sources", [])
    alleles = [
        PredictedAllele(
            str(i),
            value,
            (),
            len(value),
            0,
            independent_haplotype_evidence=isinstance(flags, list)
            and i < len(flags)
            and flags[i] is True,
            sequence_source=sources[i] if isinstance(sources, list) and i < len(sources) else None,
        )
        for i, value in enumerate(values)
    ]
    assignment = match_alleles(
        [TruthHaplotype(str(i), value, ()) for i, value in enumerate(expected)], alleles
    )
    recoverable = _recoverable_prediction_indices(alleles)
    alternatives = [
        [
            {
                "truth_allele": ti,
                "predicted_allele": pi,
                "edit_distance": assignment.distance_matrix[ti][pi],
                "length_error_bp": len(values[pi]) - len(expected[ti]),
                "exact": expected[ti] == values[pi],
                "independent_recovery": pi in recoverable,
            }
            for ti, pi in pairs
        ]
        for pairs in assignment.alternatives
    ]
    observed_lengths, expected_lengths = sorted(map(len, values)), sorted(map(len, expected))
    literal = sorted(values) == sorted(expected)
    result.update(
        sequence_equal=literal and len(recoverable) == len(values) and callable_run,
        literal_sequence_equal=literal,
        sequence_length_equal=observed_lengths == expected_lengths,
        sequence_length_error_bp=[
            a - b for a, b in zip(observed_lengths, expected_lengths, strict=True)
        ]
        if len(values) == len(expected)
        else None,
        sequence_assignments=alternatives,
        sequence_edit_distance=assignment.cost,
        literal_exact_alleles=min(sum(pair["exact"] for pair in pairs) for pairs in alternatives),
        independent_exact_alleles=min(
            sum(pair["exact"] and pair["independent_recovery"] for pair in pairs)
            for pairs in alternatives
        )
        if callable_run
        else 0,
        sequence_intervals=[item[1] for item in normalized],
        sequence_comparison_reason=None,
    )
    return result


def validate_truth(data: Json, inventory: Json) -> Json:
    """Validate ledger structure and source eligibility without inferring truth.

    Every biological mapping is explicit. Independent confirmations require independent
    sources. Reported known controls are explicitly categorized and scored separately;
    comparator-only observations cannot establish presence or absence. Return a copy so
    normalization or downstream presentation cannot mutate input truth.
    """
    runs = _inventory_runs(inventory)
    _object(data, "truth")
    if data.get("schema_version") != 1:
        raise ValueError("unsupported truth schema_version")
    sources: Json = {}
    for source in _list(data.get("sources"), "sources"):
        _object(source, "source")
        identifier = _text(source.get("id"), "source id")
        if identifier in sources:
            raise ValueError(f"duplicate source id: {identifier}")
        url = urlparse(_text(source.get("url"), "source url"))
        if url.scheme not in ("https", "http") or not url.netloc:
            raise ValueError("source url must be an HTTP(S) URL")
        _text(source.get("location"), "source location")
        if not isinstance(source.get("independent"), bool):
            raise ValueError("source independent must be explicit boolean")
        sources[identifier] = source
    identities: set[str] = set()
    assigned: set[str] = set()
    for sample in _list(data.get("samples"), "samples"):
        _object(sample, "sample")
        identity = _text(sample.get("biological_sample"), "biological_sample")
        if identity in identities:
            raise ValueError(f"duplicate biological sample: {identity}")
        identities.add(identity)
        if sample.get("identity_status", "resolved") not in ("resolved", "unresolved"):
            raise ValueError("unsupported identity_status")
        _references(sample.get("identity_source_ids"), sources, "identity_source_ids")
        accessions = _list(sample.get("run_accessions"), "run_accessions")
        if not accessions:
            raise ValueError("sample needs run_accessions")
        for accession in accessions:
            if not isinstance(accession, str) or accession not in runs:
                raise ValueError("truth run absent from inventory")
            if accession in assigned:
                raise ValueError(f"duplicate truth run mapping: {accession}")
            assigned.add(accession)
        _list(sample.get("relationships"), "relationships")
        _list(sample.get("limitations"), "limitations")
        events: set[str] = set()
        for event in _list(sample.get("event_truth"), "event_truth"):
            _object(event, "event truth")
            name = _text(event.get("event"), "event")
            if name in events:
                raise ValueError(f"duplicate event truth: {name}")
            events.add(name)
            status = event.get("status")
            if status not in ("present", "absent", "unknown"):
                raise ValueError("unsupported event truth status")
            category = _category(event)
            if category not in (
                "independent_confirmation",
                "reported_known_control",
                "comparator_only",
                "unknown",
            ):
                raise ValueError("unsupported evidence category")
            if status != "unknown" and category in ("comparator_only", "unknown"):
                raise ValueError("comparator/unknown category cannot assert confirmed truth")
            if event.get("resolution") != "event_identity":
                raise ValueError("unsupported event truth resolution")
            if any(event.get(field) is not None for field in ("repeat_index", "allele")):
                raise ValueError("event_identity truth cannot assert position or allele")
            refs = _list(event.get("source_ids"), "event source_ids")
            if status != "unknown" or refs:
                _references(
                    refs,
                    sources,
                    "event source_ids",
                    independent=status != "unknown" and category == "independent_confirmation",
                )
            if sample.get("identity_status") == "unresolved" and status != "unknown":
                raise ValueError("unresolved identity cannot carry confirmed truth")
        if "sequence_truth" not in sample:
            raise ValueError("sequence_truth must be explicit, including null")
        _sequence_truth(sample["sequence_truth"], sources)
        if sample.get("identity_status") == "unresolved" and sample["sequence_truth"] is not None:
            raise ValueError("unresolved identity cannot carry sequence truth")
    return deepcopy(data)


def hydrate_truth(ledger: dict[str, Any], cache_root: Path) -> dict[str, Any]:
    """Resolve UCSC sequence descriptors into checksum-verified local truth.

    Source intervals must already be curated as zero-based half-open coordinates.
    Reverse-complement only when explicitly declared, then verify the sequence
    length and SHA256 before publishing a reusable cache entry.
    """
    result = deepcopy(ledger)
    cache_root.mkdir(parents=True, exist_ok=True)
    for sample in result["samples"]:
        truth = sample.get("sequence_truth")
        if truth is None or "sequence_records" not in truth:
            continue
        sequences = []
        for descriptor in truth["sequence_records"]:
            url = descriptor["url"]
            if urlparse(url).scheme != "https" or descriptor["strand"] not in ("+", "-"):
                raise ValueError("sequence source requires HTTPS and explicit strand")
            cache = cache_root / (object_hash(descriptor) + ".json")
            if cache.exists():
                raw = json.loads(cache.read_text())
            else:
                with urllib.request.urlopen(url, timeout=60) as response:
                    raw = json.loads(response.read(1024 * 1024))
            dna = raw["dna"].upper()
            if not dna or set(dna) - set("ACGT"):
                raise ValueError("invalid independent sequence alphabet")
            if descriptor["strand"] == "-":
                dna = dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            digest = hashlib.sha256(dna.encode("ascii")).hexdigest()
            if digest != descriptor["sha256"] or len(dna) != descriptor["length"]:
                raise ValueError("independent sequence checksum/length mismatch")
            if not cache.exists():
                write_json(cache, raw)
            sequences.append(dna)
        truth["sequences"] = sequences
        truth["sha256"] = [d["sha256"] for d in truth["sequence_records"]]
    return result
