"""Source-backed clinical endpoints, separate from simulated haplotype evaluation.

An event name is compared literally: a different alarm cannot recover a confirmed
mutation. Position and allele labels are not inferred from event-only truth. Run
artifacts are revalidated locally by the runner before granting callable credit.
The ledger records provenance assertions; checking that a cited publication really
supports each assertion remains an independent scientific-review responsibility.
"""

from __future__ import annotations

from collections import Counter
from copy import deepcopy

from muc_one_span.clinical_truth import (
    ARMS as ARMS,
)
from muc_one_span.clinical_truth import (
    Json as Json,
)
from muc_one_span.clinical_truth import (
    _category as _category,
)
from muc_one_span.clinical_truth import (
    _dna as _dna,
)
from muc_one_span.clinical_truth import (
    _inventory_runs as _inventory_runs,
)
from muc_one_span.clinical_truth import (
    _list as _list,
)
from muc_one_span.clinical_truth import (
    _normalize_sequence as _normalize_sequence,
)
from muc_one_span.clinical_truth import (
    _object as _object,
)
from muc_one_span.clinical_truth import (
    _references as _references,
)
from muc_one_span.clinical_truth import (
    _sequence_comparison as _sequence_comparison,
)
from muc_one_span.clinical_truth import (
    _sequence_truth as _sequence_truth,
)
from muc_one_span.clinical_truth import (
    _text as _text,
)
from muc_one_span.clinical_truth import (
    validate_truth as validate_truth,
)

STATUSES = (
    "completed",
    "insufficient_evidence",
    "execution_failed",
    "invalid_artifacts",
    "unsupported_input",
    "unattempted",
)


def _inventory_matches(run: Json, record: Json) -> bool:
    """Bind scoring to this inventory, beyond the record's self-consistency."""
    try:
        bound = record["provenance"]["run"]
        fields = (
            "run_accession",
            "sample_accession",
            "experiment_accession",
            "study_accession",
            "arm",
            "platform",
        )
        if any(run.get(field) != bound.get(field) for field in fields):
            return False
        expected = [
            {field: item[field] for field in ("url", "bytes", "md5")}
            for item in run.get("files", [])
        ]
        recorded = [
            {field: item[field] for field in ("url", "bytes", "md5")}
            for item in bound.get("files", [])
        ]
        return expected == recorded
    except (KeyError, TypeError, AttributeError):
        return False


def _validated_record(record: Json) -> bool:
    # Deferred import keeps clinical truth usable independently of execution.
    from muc_one_span.clinical_runner import validate_record

    return validate_record(record)


def _ratio(numerator: int, denominator: int, reason: str) -> Json:
    return {
        "numerator": numerator,
        "denominator": denominator,
        "value": numerator / denominator if denominator else None,
        "reason": None if denominator else reason,
    }


def _summary(rows: list[Json]) -> Json:
    counts = Counter(row["status"] for row in rows)
    return {
        "eligible_runs": len(rows),
        "biological_samples": len(
            {row["biological_sample"] for row in rows if row["identity_resolved"]}
        ),
        "status_counts": {status: counts[status] for status in STATUSES},
        "execution_success": _ratio(
            sum(row["execution_completed"] for row in rows), len(rows), "no eligible runs"
        ),
        "callability": _ratio(sum(row["callable"] for row in rows), len(rows), "no eligible runs"),
        "insufficient_evidence": _ratio(
            counts["insufficient_evidence"], len(rows), "no eligible runs"
        ),
    }


def _event_summary(
    rows: list[Json], event: str, category: str = "independent_confirmation"
) -> Json:
    label = (
        "independently confirmed"
        if category == "independent_confirmation"
        else "reported known-control"
    )
    eligible = [row for row in rows if row["event_results"][event]["evidence_category"] == category]
    positives = [row for row in eligible if row["event_results"][event]["truth"] == "present"]
    negatives = [row for row in eligible if row["event_results"][event]["truth"] == "absent"]
    callable_positive = [row for row in positives if row["callable"]]
    callable_negative = [row for row in negatives if row["callable"]]
    recovered = sum(row["event_results"][event]["recovered"] is True for row in positives)
    true_negative = sum(
        row["event_results"][event]["detected"] is False for row in callable_negative
    )
    biological_positive = {
        row["biological_sample"] for row in positives if row["identity_resolved"]
    }
    biological_recovered = {
        row["biological_sample"]
        for row in positives
        if row["identity_resolved"] and row["event_results"][event]["recovered"] is True
    }
    return {
        "biological_recovery_any_run": _ratio(
            len(biological_recovered),
            len(biological_positive),
            f"no {label} biological positives",
        ),
        "evidence_category": category,
        "eligible_positive_runs": len(positives),
        "eligible_negative_runs": len(negatives),
        "confirmed_positive_runs": len(positives) if category == "independent_confirmation" else 0,
        "confirmed_negative_runs": len(negatives) if category == "independent_confirmation" else 0,
        "unknown_truth_runs": len(rows) - len(positives) - len(negatives),
        "all_positive_recovery": _ratio(recovered, len(positives), f"no {label} positive truth"),
        "supported_positive_recovery": _ratio(
            sum(row["event_results"][event]["supported_recovered"] is True for row in positives),
            len(positives),
            f"no {label} positive truth",
        ),
        "callable_positive_recovery": _ratio(
            recovered, len(callable_positive), f"no callable {label} positives"
        ),
        "callable_specificity": _ratio(
            true_negative, len(callable_negative), f"no callable {label} negatives"
        ),
        "uncallable_positive_runs": len(positives) - len(callable_positive),
        "uncallable_negative_runs": len(negatives) - len(callable_negative),
    }


def _row(run: Json, sample: Json | None, record: Json | None, endpoints: list[str]) -> Json:
    status = record["status"] if record is not None else "unattempted"
    execution_completed = (
        status == "completed" and record is not None and record.get("exit_code") == 0
    )
    events = record.get("events") if record else None
    valid_events = isinstance(events, list) and all(
        isinstance(event, dict)
        and "event" in event
        and (event["event"] is None or (isinstance(event["event"], str) and event["event"].strip()))
        for event in events
    )
    if status == "completed" and (
        not execution_completed
        or not valid_events
        or not _inventory_matches(run, record or {})
        or not _validated_record(record or {})
    ):
        status = "invalid_artifacts"
    execution_completed = status == "completed"
    analysis_state = record.get("analysis_state") if record else None
    callable_run = status == "completed" and analysis_state == "completed"
    names = (
        {event["event"] for event in events or [] if event["event"] is not None}
        if callable_run
        else set()
    )
    assertions = {item["event"]: item for item in sample["event_truth"]} if sample else {}
    results = {}
    for endpoint in endpoints:
        assertion = assertions.get(endpoint, {})
        truth_status = assertion.get("status", "unknown")
        detected = endpoint in names if callable_run else None
        results[endpoint] = {
            "truth": truth_status,
            "evidence_category": _category(assertion),
            "source_ids": assertion.get("source_ids", []),
            "resolution": assertion.get("resolution"),
            "detected": detected,
            "recovered": detected is True if truth_status == "present" else None,
            "supported_recovered": any(
                item["event"] == endpoint and item.get("supported") is True for item in events or []
            )
            if callable_run and truth_status == "present"
            else False
            if truth_status == "present"
            else None,
            "wrong_positive_alarm": bool(events) and endpoint not in names
            if callable_run and truth_status == "present"
            else None,
        }
    sequence = sample["sequence_truth"] if sample else None
    return {
        "run_accession": run["run_accession"],
        "arm": run["arm"],
        "biological_sample": sample["biological_sample"] if sample else None,
        "identity_resolved": sample is not None
        and sample.get("identity_status", "resolved") == "resolved",
        "status": status,
        "recorded_status": record["status"] if record else None,
        "execution_completed": execution_completed,
        "callable": callable_run,
        "analysis_state": analysis_state,
        "events": deepcopy(events) if callable_run else None,
        "event_results": results,
        "sequence_truth_available": sequence is not None,
        **_sequence_comparison(sequence, record, status == "completed", callable_run),
        "limitations": sample["limitations"]
        if sample
        else ["No source-backed identity/truth mapping"],
    }


def score_cohort(inventory: Json, truth: Json, records: list[Json]) -> Json:
    """Score every eligible inventory run; retain missing, failed and unknown cases.

    All-positive recovery counts failed/no-call positives as unrecovered. Conditional
    specificity uses only callable, independently confirmed negatives. Replicate
    groups are displayed without treating repeated libraries as new participants.
    No statistical independence or clinical performance generalization is implied.
    """
    runs = _inventory_runs(inventory)
    ledger = validate_truth(truth, inventory)
    indexed = {}
    for record in records:
        _object(record, "record")
        accession = record.get("run_accession")
        if accession not in runs:
            raise ValueError("run record absent from inventory")
        if accession in indexed:
            raise ValueError(f"duplicate run record: {accession}")
        if record.get("schema_version") != 1 or record.get("status") not in STATUSES:
            raise ValueError("unsupported run record schema or status")
        if record.get("arm") != runs[accession]["arm"]:
            raise ValueError("record arm disagrees with inventory")
        indexed[accession] = record
    samples = {
        accession: sample for sample in ledger["samples"] for accession in sample["run_accessions"]
    }
    endpoints = sorted(
        {event["event"] for sample in ledger["samples"] for event in sample["event_truth"]}
    )
    rows = [
        _row(run, samples.get(accession), indexed.get(accession), endpoints)
        for accession, run in runs.items()
        if run["arm"] in ARMS
    ]
    arms = {}
    for arm in ARMS:
        selected = [row for row in rows if row["arm"] == arm]
        arms[arm] = {
            **_summary(selected),
            "events": {event: _event_summary(selected, event) for event in endpoints},
            "reported_controls": {
                event: _event_summary(selected, event, "reported_known_control")
                for event in endpoints
            },
        }
    groups = []
    for sample in ledger["samples"]:
        selected = [row for row in rows if row["biological_sample"] == sample["biological_sample"]]
        if selected:
            groups.append(
                {
                    "biological_sample": sample["biological_sample"],
                    "identity_status": sample.get("identity_status", "resolved"),
                    "run_accessions": [row["run_accession"] for row in selected],
                    "relationships": sample["relationships"],
                    "limitations": sample["limitations"],
                    "callable_runs": sum(row["callable"] for row in selected),
                    "events": {
                        event: {
                            "truth": selected[0]["event_results"][event]["truth"],
                            "evidence_category": selected[0]["event_results"][event][
                                "evidence_category"
                            ],
                            "recovered_runs": sum(
                                row["event_results"][event]["recovered"] is True for row in selected
                            ),
                        }
                        for event in endpoints
                    },
                }
            )
    sequence_rows = [row for row in rows if row["sequence_truth_available"]]
    return {
        "schema_version": 1,
        **_summary(rows),
        "arms": arms,
        "events": {event: _event_summary(rows, event) for event in endpoints},
        "reported_controls": {
            event: _event_summary(rows, event, "reported_known_control") for event in endpoints
        },
        "runs": rows,
        "biological_groups": groups,
        "unmapped_runs": [row["run_accession"] for row in rows if row["biological_sample"] is None],
        "unresolved_identity_runs": [
            row["run_accession"] for row in rows if not row["identity_resolved"]
        ],
        "excluded_runs": [accession for accession, run in runs.items() if run["arm"] == "excluded"],
        "sequence_concordance": _ratio(
            sum(row["sequence_equal"] is True for row in sequence_rows),
            len(sequence_rows),
            "no independently established full sequence truth",
        ),
        "literal_sequence_concordance": _ratio(
            sum(row["literal_sequence_equal"] is True for row in sequence_rows),
            len(sequence_rows),
            "no independently established full sequence truth",
        ),
        "sequence_length_concordance": _ratio(
            sum(row["sequence_length_equal"] is True for row in sequence_rows),
            len(sequence_rows),
            "no independently established full sequence truth",
        ),
        "sequence_comparable_runs": sum(row["sequence_equal"] is not None for row in sequence_rows),
        "sources": ledger["sources"],
        "provenance_boundary": "Callable records revalidated against local hashed artifacts; source interpretation requires independent scientific review.",
    }
