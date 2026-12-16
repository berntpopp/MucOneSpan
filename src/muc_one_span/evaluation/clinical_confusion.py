"""Clinical-decision confusion matrix scoring simulated truth against caller calls."""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from muc_one_span.config import RepeatDictionary, apply_mutation
from muc_one_span.evaluation.models import TruthSample
from muc_one_span.report import compute_clinical_decision

_PLACEHOLDER_LENGTH = 60
_FALSE_NEGATIVE_DECISIONS = ("NO_PATHOGENIC_VARIANT_DETECTED", "NO_CALL")


def net_length_change(definition: dict[str, Any]) -> int:
    """Return the net base-count change ``apply_mutation`` produces for *definition*.

    Applies ``definition["changes"]`` to a neutral 60-base placeholder sequence with
    the same helper the caller's classifier uses (``muc_one_span.config.apply_mutation``),
    so insert/delete/delete_insert length arithmetic never drifts from that ground truth.
    """
    placeholder = "A" * _PLACEHOLDER_LENGTH
    mutated = apply_mutation(placeholder, definition["changes"])
    return len(mutated) - len(placeholder)


def truth_class(truth: TruthSample, rd: RepeatDictionary) -> str:
    """Classify simulated truth as ``pathogenic``, ``non_muc1_fs_frameshift``, ``benign``, or ``normal``.

    Only canonical ``+1 mod 3`` MUC1-fs-producing frameshifts are ``pathogenic``;
    ``-1/+2 mod 3`` frameshifts and premature-stop-truncated alleles classify as
    ``non_muc1_fs_frameshift``; in-frame indels classify as ``benign``.
    """
    has_events = any(hap.events for hap in truth.haplotypes)
    if not has_events:
        return "normal"
    hap_classes: list[str] = []
    for hap in truth.haplotypes:
        if not hap.events:
            continue
        if hap.muc1_fs is not None:
            if hap.muc1_fs.get("produces_muc1_fs") is True:
                hap_classes.append("pathogenic")
            elif (
                hap.muc1_fs.get("reading_frame_shift") == "+2_mod3"
                or hap.muc1_fs.get("premature_stop_before_canonical_ptc") is True
            ):
                hap_classes.append("non_muc1_fs_frameshift")
            else:
                hap_classes.append("benign")
            continue
        for event in hap.events:
            if not event.name:
                continue
            rem = net_length_change(rd.mutations[event.name]) % 3
            if rem == 1:
                hap_classes.append("pathogenic")
            elif rem == 2:
                hap_classes.append("non_muc1_fs_frameshift")
            else:
                hap_classes.append("benign")
    if "pathogenic" in hap_classes:
        return "pathogenic"
    if "non_muc1_fs_frameshift" in hap_classes:
        return "non_muc1_fs_frameshift"
    return "benign"


def predicted_clinical(result_dir: Path) -> dict[str, Any]:
    """Return the caller's clinical decision and its banner details as ``reasons``.

    ``reasons`` is ``compute_clinical_decision(summary)["details"]`` for every
    decision: the gate reasons of an INCONCLUSIVE banner, the findings and
    quality caveats of a PATHOGENIC one, the allele lines of a negative one.
    An unreadable summary is ``NO_CALL`` without reasons.
    """
    no_call: dict[str, Any] = {"decision": "NO_CALL", "reasons": []}
    try:
        # RecursionError: json.loads uses a recursive parser, so a pathologically
        # nested-but-syntactically-valid document (e.g. thousands of "[") can blow the
        # interpreter's recursion limit instead of raising a JSON decode error.
        summary = json.loads((result_dir / "summary.json").read_text())
    except (OSError, ValueError, RecursionError):
        return no_call
    try:
        # A malformed-but-valid-JSON shape (e.g. a list instead of an object) always
        # surfaces here as one of these three types: AttributeError (no .get on a
        # non-dict), KeyError (missing "state"/expected key), or TypeError (wrong
        # argument shape passed further down) — checked against compute_clinical_decision.
        decision = compute_clinical_decision(summary)
    except (AttributeError, KeyError, TypeError):
        return no_call
    return {"decision": str(decision["state"]), "reasons": [str(r) for r in decision["details"]]}


def predicted_decision(result_dir: Path) -> str:
    """Return the caller's 3-state clinical decision, or ``NO_CALL`` when unreadable."""
    return str(predicted_clinical(result_dir)["decision"])


def confusion(rows: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """Tally truth-class x decision counts and clinical-safety error rates.

    Every row's ``clinical`` sub-dict is counted, including rows with a ``None`` truth
    (invalid or unattempted runs), so denominators are never dropped.
    """
    matrix: dict[Any, Counter[str]] = defaultdict(Counter)
    inconclusive = 0
    critical_false_negative = 0
    false_positive_normal = 0
    false_positive_benign = 0
    false_positive_non_muc1_fs = 0
    benign_total = 0
    benign_true_negative = 0
    benign_inconclusive = 0
    non_muc1_fs_total = 0
    for row in rows:
        clinical = row["clinical"]
        truth, decision = clinical["truth"], clinical["decision"]
        matrix[truth][decision] += 1
        if decision == "INCONCLUSIVE":
            inconclusive += 1
        if truth == "pathogenic" and decision in _FALSE_NEGATIVE_DECISIONS:
            critical_false_negative += 1
        if truth == "benign":
            benign_total += 1
            if decision == "NO_PATHOGENIC_VARIANT_DETECTED":
                benign_true_negative += 1
            elif decision == "INCONCLUSIVE":
                benign_inconclusive += 1
        if truth == "non_muc1_fs_frameshift":
            non_muc1_fs_total += 1
        if decision == "PATHOGENIC":
            if truth == "normal":
                false_positive_normal += 1
            elif truth == "benign":
                false_positive_benign += 1
            elif truth == "non_muc1_fs_frameshift":
                false_positive_non_muc1_fs += 1
    return {
        "matrix": {key: dict(counts) for key, counts in matrix.items()},
        "critical_false_negative": critical_false_negative,
        "false_positive_normal": false_positive_normal,
        "false_positive_benign": false_positive_benign,
        "false_positive_non_muc1_fs": false_positive_non_muc1_fs,
        "benign_true_negative": benign_true_negative,
        "benign_inconclusive": benign_inconclusive,
        "benign_specificity": (
            (benign_total - false_positive_benign) / benign_total if benign_total else None
        ),
        "non_muc1_fs_rejection_rate": (
            (non_muc1_fs_total - false_positive_non_muc1_fs) / non_muc1_fs_total
            if non_muc1_fs_total
            else None
        ),
        "inconclusive_rate": inconclusive / len(rows) if rows else None,
    }
