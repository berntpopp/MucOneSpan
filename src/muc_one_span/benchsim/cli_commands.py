"""Report, realism, and calibration subcommand implementations for ``scripts/benchsim.py``.

Kept in the package (parallel to ``benchsim.calibration_cli``) so ``scripts/benchsim.py``
stays well under the repository's 650-line file-size gate while preserving its CLI
surface and test monkeypatch hooks.
"""

from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from functools import partial
from pathlib import Path
from typing import Any

from muc_one_span.benchsim.atlas import build_atlas, render_atlas
from muc_one_span.benchsim.calibration import (
    CALIBRATION_SPLIT,
    CalibrationRequest,
    EvaluateFn,
    check_split,
    run_calibration,
)
from muc_one_span.benchsim.calibration_grid import LENGTHS_STAGE
from muc_one_span.benchsim.calibration_lengths import evaluate_lengths_stage
from muc_one_span.benchsim.calibration_report import build_report
from muc_one_span.benchsim.provenance import (
    caller_record,
    git_commit,
    report_provenance,
    write_caller,
)
from muc_one_span.benchsim.realism_targets import INDICATIVE_NOTE, target_note
from muc_one_span.benchsim.report import (
    decide,
    first_evaluation,
    mark_first_evaluation,
    normalize_rows,
    render_markdown,
)
from muc_one_span.benchsim.report_tables import build_tables, render_engine_tables
from muc_one_span.benchsim.targets import render_targets, targets_by_set


def write_json(path: Path, data: dict[str, Any]) -> None:
    """Write formatted strict JSON (rejecting NaN/Infinity)."""
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def load_cases(split_dir: Path) -> dict[str, dict[str, Any]]:
    """Read ``manifest.jsonl`` from *split_dir* keyed by ``design_id``."""
    manifest = split_dir / "manifest.jsonl"
    if not manifest.is_file():
        raise SystemExit(f"manifest not found: {manifest}")
    rows = [json.loads(line) for line in manifest.read_text().splitlines() if line.strip()]
    return {row["design_id"]: row for row in rows}


def build_set_sections(
    args: argparse.Namespace, rows: dict[str, list[dict[str, Any]]]
) -> dict[str, dict[str, Any]]:
    """Tables and reason atlas per benchmark set, headline set first."""
    sets = args.bench.sets
    present = {r["bench_set"] for engine_rows in rows.values() for r in engine_rows}
    out: dict[str, dict[str, Any]] = {}
    for name in sets.order(present):
        sub = {
            e: [r for r in engine_rows if r["bench_set"] == name] for e, engine_rows in rows.items()
        }
        definition = sets.definitions.get(name)
        out[name] = {
            "headline": name == sets.headline,
            "description": definition.description if definition else None,
            "n_cases": len(sub[args.baseline]),
            "tables": {e: build_tables(r, args.bench.report) for e, r in sub.items()},
            "atlas": {e: build_atlas(r, args.split, args.bench.atlas) for e, r in sub.items()},
        }
    return out


def run_report_command(
    args: argparse.Namespace,
    *,
    root: Path,
    audit: dict[str, Any] | None,
    prereg_path: Path,
    results: Path,
    here: Path,
    run_tool_fn: Callable[..., str],
) -> int:
    """Tables and atlas per set and engine, rule on the headline set: report.json + report.md."""
    if audit is not None:
        audit["test_first_evaluated_at"] = first_evaluation(prereg_path)
    cases = load_cases(root / args.split)
    engines = [args.baseline] + ([args.candidate] if args.candidate else [])
    rows: dict[str, list[dict[str, Any]]] = {}
    for engine in engines:
        path = results / engine / "evaluation.json"
        if not path.is_file():
            raise SystemExit(f"missing {path}; run `benchsim evaluate` first")
        try:
            rows[engine] = normalize_rows(
                json.loads(path.read_text()), cases, args.bench.sets.legacy
            )
        except (KeyError, ValueError) as exc:
            raise SystemExit(f"cannot normalize {path}: {exc}") from exc
    headline = args.bench.sets.headline
    decision, header = None, {}
    if args.candidate and any(r["bench_set"] == headline for r in rows[args.baseline]):
        try:
            decision = decide(rows, args.baseline, args.candidate, args.bench)
        except ValueError as exc:
            raise SystemExit(
                f"`{args.baseline}` and `{args.candidate}` were scored on different cases "
                f"({exc}); evaluate both engines on the same manifest"
            ) from exc
        header = decision
    elif args.candidate:
        header = {
            "note": f"Decision: not evaluated (no `{headline}` cases; the rule applies "
            f"to the `{headline}` set only)."
        }
    sets = build_set_sections(args, rows)
    alpha = args.bench.report.alpha
    targets = {e: targets_by_set(r, args.bench.targets, alpha) for e, r in rows.items()}
    report = {
        "split": args.split,
        "preregistration": audit,
        "provenance": report_provenance(
            git_commit(here, run_tool_fn), {e: results / e for e in engines}, cases
        ),
        "bench_config_sha256": args.bench.sha256(),
        "decision": decision,
        "headline_set": headline,
        "set_order": list(sets),
        "sets": sets,
        "targets": targets,  # every engine, every targeted set; absent sets not present
        "engines": {engine: {"rows": r} for engine, r in rows.items()},
    }
    write_json(results / "report.json", report)
    parts = [render_markdown(header)]
    if decision is None:
        parts += [
            f"## Absolute targets: engine `{e}` (descriptive; no decision)\n\n{render_targets(t)}"
            for e, t in targets.items()
            if render_targets(t)
        ]
    for name, section in sets.items():
        label = f"Set `{name}`" + (" (headline)" if section["headline"] else "")
        about = f"{section['description']}\n\n" if section["description"] else ""
        parts += [
            f"## {label}: engine `{e}` ({section['n_cases']} cases)\n\n{about}"
            f"{render_atlas(section['atlas'][e], args.bench.atlas)}"
            f"{render_engine_tables(t, args.bench.report)}"
            for e, t in section["tables"].items()
        ]
    (results / "report.md").write_text("\n".join(parts))
    print(f"report: {results / 'report.json'}")
    return 0


def run_realism_command(
    args: argparse.Namespace,
    *,
    root: Path,
    audit: dict[str, Any] | None,
    prereg_path: Path,
    case_metrics_fn: Callable[..., dict[str, Any]],
    realism_aggregate_fn: Callable[..., dict[str, Any]],
    realism_compare_fn: Callable[..., dict[str, Any]],
    load_targets_fn: Callable[[], dict[str, Any]],
) -> int:
    """Task 9 realism metrics over a split, aggregated and compared per profile."""
    if audit is not None:  # realism reads test truth: unseals under this rule
        mark_first_evaluation(prereg_path, audit["sha256"])
    split_dir = root / args.split
    per_set: dict[str, dict[str, list[dict[str, Any]]]] = {}
    failures = []
    for design_id, case in sorted(load_cases(split_dir).items()):
        if case.get("status") != "ok":
            failures.append({"design_id": design_id, "error": f"status {case.get('status')}"})
            continue
        try:
            metrics = case_metrics_fn(
                split_dir / design_id, args.muconeup_config, args.flank_fasta, args.bench.realism
            )
        except (OSError, ValueError, KeyError, IndexError) as exc:
            failures.append({"design_id": design_id, "error": f"{type(exc).__name__}: {exc}"})
            continue
        name = (case.get("design") or {}).get("bench_set") or args.bench.sets.legacy
        per_set.setdefault(name, {}).setdefault(case["profile"], []).append(metrics)
    targets = load_targets_fn()
    sets: dict[str, Any] = {}
    for name in args.bench.sets.order(per_set):
        profiles: dict[str, Any] = {}
        for profile, cases in sorted(per_set[name].items()):
            agg = realism_aggregate_fn(cases, args.bench.realism)
            try:
                checks = realism_compare_fn(agg, targets, profile, args.bench.realism)
            except KeyError:
                checks = None  # no public target section for this profile
            except ValueError as exc:
                raise SystemExit(f"realism settings do not match the targets: {exc}") from exc
            note = target_note(targets, profile)
            profiles[profile] = {
                "n_cases": len(cases),
                "note": note,
                "aggregate": agg,
                "compare": checks,
            }
        sets[name] = {"profiles": profiles}
    write_json(
        split_dir / "realism.json",
        {
            "split": args.split,
            "bench_config_sha256": args.bench.sha256(),
            "indicative": INDICATIVE_NOTE,
            "sets": sets,
            "failures": failures,
        },
    )
    lines = [f"# Realism: {args.split}", "", INDICATIVE_NOTE, ""]
    for name, section in sets.items():
        lines += [f"## Set `{name}`", ""]
        for profile, res in section["profiles"].items():
            lines += [f"### {profile} ({res['n_cases']} cases)", "", f"Scope: {res['note']}.", ""]
            if res["compare"] is None:
                lines += ["No public target section.", ""]
                continue
            lines += ["| check | pass |", "|---|---|"]
            lines += [f"| {k} | {v['pass']} |" for k, v in res["compare"].items()] + [""]
    lines += [f"Failures: {len(failures)}"]
    (split_dir / "realism.md").write_text("\n".join(lines) + "\n")
    print(f"realism: {split_dir / 'realism.json'} ({len(failures)} failures)")
    return 0


def run_calibrate_command(
    args: argparse.Namespace,
    *,
    root: Path,
    here: Path,
    models: dict[str, str | None],
    model_lookup_fn: Callable[[dict[str, str | None], str], str],
    run_tool_fn: Callable[..., str],
    run_split_fn: Callable[..., Any],
    run_lengths_stage_fn: Callable[..., Any],
    evaluate_fn_factory: Callable[[], EvaluateFn],
) -> int:
    """Run and score every point of a settings grid (resumable; test refused)."""
    check_split(args.split)
    if args.stage == LENGTHS_STAGE and args.engine != "hybrid":
        raise SystemExit("--stage lengths requires --engine hybrid")
    evaluate_fn: EvaluateFn
    if args.stage == LENGTHS_STAGE:
        evaluate_fn = evaluate_lengths_stage

        def run_point(manifest: Path, results: Path, config: Path) -> Any:
            return run_lengths_stage_fn(manifest, results, config, engine=args.engine)
    else:
        threads = args.threads if args.threads is not None else args.bench.run.threads
        model_for = partial(model_lookup_fn, models)
        evaluate_fn = evaluate_fn_factory()
        commit = git_commit(here, run_tool_fn)

        def run_point(manifest: Path, results: Path, config: Path) -> Any:
            records = run_split_fn(
                manifest, [args.engine], results, model_for, threads, args.jobs, config=config
            )
            write_caller(results / args.engine, caller_record(args.engine, commit))
            return records

    request = CalibrationRequest(
        args.split,
        args.name or args.grid.stem,
        args.engine,
        args.grid,
        args.config,
        root,
        stage=args.stage,
    )
    return run_calibration(request, run_point, evaluate_fn)


def run_calibrate_report_command(args: argparse.Namespace, *, root: Path) -> int:
    """Rank a calibration under OBJECTIVE.json and write the recommended config."""
    check_split(args.split)
    shift = (args.shift_from, load_cases(root / CALIBRATION_SPLIT)) if args.shift_from else None
    cases = load_cases(root / args.split)
    return build_report(root, args.split, args.name, args.objective, cases, args.bench, shift)
