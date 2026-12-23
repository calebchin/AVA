"""Evaluate per-variant adjudication outputs against a ground-truth CSV."""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections.abc import Sequence
from pathlib import Path
from typing import Any

_REAL_LABELS = frozenset({"true", "real", "1"})
_ARTIFACT_LABELS = frozenset({"false", "artifact", "0"})
_REQUIRED_LABEL_COLUMNS = frozenset(
    {"variant_id", "chrom", "pos", "ref", "alt", "label"}
)
_SCORED_FIELDS = (
    "variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "set",
    "true_vaf",
    "true_depth",
    "truth_label",
    "pred_verdict",
    "pred_p_real",
    "pred_confidence",
    "correct",
)


def _load_csv(path: Path, required_columns: frozenset[str]) -> list[dict[str, str]]:
    """Read a CSV file, verify required columns, and return stripped rows."""
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fieldnames = set(reader.fieldnames or ())
        missing = sorted(required_columns - fieldnames)
        if missing:
            raise ValueError(f"{path} is missing required columns: {missing}")
        rows: list[dict[str, str]] = []
        for row in reader:
            cleaned: dict[str, str] = {}
            for k, v in row.items():
                if k is None or v is None:
                    raise ValueError(
                        f"{path}:{reader.line_num} has a different number of columns "
                        "than the header"
                    )
                cleaned[k] = v.strip()
            rows.append(cleaned)
        return rows


def _validate_variant_id(variant_id: str) -> None:
    """Raise `ValueError` if `variant_id` is not a single safe path component."""
    if (
        not variant_id
        or variant_id in (".", "..")
        or "/" in variant_id
        or "\\" in variant_id
        or "\x00" in variant_id
        or Path(variant_id).name != variant_id
    ):
        raise ValueError(f"Invalid variant_id: {variant_id!r}")


def _parse_truth_label(raw: str, variant_id: str) -> str:
    """Normalize a ground-truth label to `'real'` or `'artifact'`."""
    value = raw.strip().lower()
    if value in _REAL_LABELS:
        return "real"
    if value in _ARTIFACT_LABELS:
        return "artifact"
    raise ValueError(f"Unrecognized ground-truth label {raw!r} for {variant_id}")


def load_prediction(
    runs_dir: Path, variant_id: str
) -> tuple[str | None, float | None, str | None]:
    """Return `(verdict, p_real, confidence)` for `variant_id` in `runs_dir`.

    Return `(None, None, None)` if the adjudication is missing or has an invalid
    verdict, and `None` for any missing or invalid `p_real` or `confidence`.
    """
    _validate_variant_id(variant_id)
    adj_path = runs_dir / variant_id / "adjudication.json"
    if not adj_path.is_file():
        return None, None, None
    try:
        data = json.loads(adj_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None, None, None
    if not isinstance(data, dict):
        return None, None, None

    verdict_obj = data["verdict_object"] if "verdict_object" in data else data
    if not isinstance(verdict_obj, dict):
        return None, None, None

    raw_verdict = verdict_obj.get("verdict")
    verdict = raw_verdict.strip().lower() if isinstance(raw_verdict, str) else ""
    if verdict not in ("real", "artifact"):
        return None, None, None

    raw_p = verdict_obj.get("p_real")
    p_real: float | None = None
    if isinstance(raw_p, (int, float)) and not isinstance(raw_p, bool):
        parsed = float(raw_p)
        if math.isfinite(parsed) and 0.0 <= parsed <= 1.0:
            p_real = parsed

    raw_conf = verdict_obj.get("confidence")
    confidence: str | None = None
    if isinstance(raw_conf, str):
        cleaned_conf = raw_conf.strip().lower()
        if cleaned_conf:
            confidence = cleaned_conf
    return verdict, p_real, confidence


def compute_metrics(rows: Sequence[dict[str, Any]]) -> dict[str, int | float | None]:
    """Return classification metrics and confusion counts for scored variant rows."""
    for r in rows:
        if r["truth_label"] not in ("real", "artifact"):
            raise ValueError(f"Invalid truth_label: {r['truth_label']!r}")

    scored = [r for r in rows if r["pred_verdict"] in ("real", "artifact")]
    n = len(scored)
    tp = sum(
        1 for r in scored if r["truth_label"] == "real" and r["pred_verdict"] == "real"
    )
    tn = sum(
        1
        for r in scored
        if r["truth_label"] == "artifact" and r["pred_verdict"] == "artifact"
    )
    fp = sum(
        1
        for r in scored
        if r["truth_label"] == "artifact" and r["pred_verdict"] == "real"
    )
    fn = sum(
        1
        for r in scored
        if r["truth_label"] == "real" and r["pred_verdict"] == "artifact"
    )

    accuracy = (tp + tn) / n if n else None
    precision = tp / (tp + fp) if (tp + fp) else None
    recall = tp / (tp + fn) if (tp + fn) else None
    f1_denom = 2 * tp + fp + fn
    f1 = 2 * tp / f1_denom if f1_denom else None
    specificity = tn / (tn + fp) if (tn + fp) else None

    return {
        "n_scored": n,
        "n_total": len(rows),
        "n_unscoreable": len(rows) - n,
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
        "accuracy": accuracy,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "specificity": specificity,
    }


def evaluate_runs(
    runs_dir: Path,
    labels_csv: Path,
    manifest_csv: Path | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Return `(scored_rows, metrics)` for `runs_dir` against `labels_csv`.

    When `manifest_csv` is given, score only the variants it lists.
    """
    if not runs_dir.is_dir():
        raise FileNotFoundError(f"runs_dir not found: {runs_dir}")

    truth_rows = _load_csv(labels_csv, _REQUIRED_LABEL_COLUMNS)
    seen_ids: set[str] = set()
    for row in truth_rows:
        vid = row["variant_id"]
        _validate_variant_id(vid)
        if vid in seen_ids:
            raise ValueError(f"Duplicate variant_id {vid!r} in {labels_csv}")
        seen_ids.add(vid)

    if manifest_csv is not None:
        manifest_rows = _load_csv(manifest_csv, frozenset({"variant_id"}))
        keep: set[str] = set()
        for row in manifest_rows:
            vid = row["variant_id"]
            _validate_variant_id(vid)
            if vid in keep:
                raise ValueError(f"Duplicate variant_id {vid!r} in {manifest_csv}")
            keep.add(vid)
        missing = sorted(keep - seen_ids)
        if missing:
            raise ValueError(
                f"{len(missing)} manifest variants not in labels, e.g. {missing[:3]}"
            )
        truth_rows = [r for r in truth_rows if r["variant_id"] in keep]

    scored_rows: list[dict[str, Any]] = []
    for row in truth_rows:
        vid = row["variant_id"]
        truth_label = _parse_truth_label(row["label"], vid)
        verdict, p_real, confidence = load_prediction(runs_dir, vid)
        scored_rows.append(
            {
                "variant_id": vid,
                "chrom": row["chrom"],
                "pos": row["pos"],
                "ref": row["ref"],
                "alt": row["alt"],
                "set": row.get("set", ""),
                "true_vaf": row.get("vaf", ""),
                "true_depth": row.get("depth", ""),
                "truth_label": truth_label,
                "pred_verdict": verdict,
                "pred_p_real": p_real,
                "pred_confidence": confidence,
                "correct": (
                    verdict == truth_label if verdict in ("real", "artifact") else None
                ),
            }
        )

    subset_names = list(dict.fromkeys(r["set"] for r in scored_rows if r["set"]))
    subsets = {
        name: compute_metrics([r for r in scored_rows if r["set"] == name])
        for name in subset_names
    }
    unscoreable_ids = [
        r["variant_id"]
        for r in scored_rows
        if r["pred_verdict"] not in ("real", "artifact")
    ]
    metrics: dict[str, Any] = {
        "overall": compute_metrics(scored_rows),
        "subsets": subsets,
        "unscoreable_variant_ids": unscoreable_ids,
    }
    return scored_rows, metrics


def format_report(metrics: dict[str, Any]) -> str:
    """Return a human-readable summary report from an evaluation metrics dictionary."""

    def _fmt(value: int | float | None) -> str:
        if value is None:
            return "n/a"
        return f"{value:.4f}" if isinstance(value, float) else str(value)

    sections: list[tuple[str, dict[str, int | float | None]]] = [
        ("OVERALL", metrics["overall"]),
        *(
            (f"{name.upper()} (n={subset['n_total']})", subset)
            for name, subset in metrics["subsets"].items()
        ),
    ]
    lines = ["Variant adjudication evaluation", "=" * 40, ""]
    for title, m in sections:
        lines.extend(
            [
                f"--- {title} ---",
                f"  scored:        {m['n_scored']} / {m['n_total']}  "
                f"(unscoreable: {m['n_unscoreable']})",
                f"  accuracy:      {_fmt(m['accuracy'])}",
                f"  precision:     {_fmt(m['precision'])}",
                f"  recall:        {_fmt(m['recall'])}",
                f"  f1:            {_fmt(m['f1'])}",
                f"  specificity:   {_fmt(m['specificity'])}",
                f"  TP={m['tp']}  TN={m['tn']}  FP={m['fp']}  FN={m['fn']}",
                "",
            ]
        )

    unscoreable = metrics["unscoreable_variant_ids"]
    if unscoreable:
        lines.append(
            f"Unscoreable variants (missing/invalid prediction): {unscoreable}"
        )
    return "\n".join(lines).rstrip() + "\n"


def main() -> None:
    """Parse CLI arguments, score adjudication runs, and write evaluation outputs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "runs_dir",
        type=Path,
        help="directory containing <variant_id>/adjudication.json",
    )
    parser.add_argument(
        "--labels",
        required=True,
        type=Path,
        help="ground-truth labeled CSV",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="CSV with a variant_id column; score only these variants",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="output directory (default: parent of runs_dir)",
    )
    args = parser.parse_args()

    runs_dir = args.runs_dir.resolve()
    out_dir = (args.out_dir or runs_dir.parent).resolve()

    scored_rows, metrics = evaluate_runs(runs_dir, args.labels, args.manifest)
    out_dir.mkdir(parents=True, exist_ok=True)

    out_csv = out_dir / "scored_variants.csv"
    out_json = out_dir / "metrics.json"
    out_txt = out_dir / "metrics.txt"

    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=_SCORED_FIELDS)
        writer.writeheader()
        writer.writerows(scored_rows)

    out_json.write_text(
        json.dumps(metrics, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    report = format_report(metrics)
    out_txt.write_text(report, encoding="utf-8")

    print(report)
    print(f"Wrote: {out_csv.name}, {out_json.name}, {out_txt.name}")


if __name__ == "__main__":
    main()
