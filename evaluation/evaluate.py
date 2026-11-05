#!/usr/bin/env python3
"""
Evaluation script for a blind variant-adjudication run.

Compares per-variant sub-agent verdicts (real / artifact) against a
ground-truth labeled CSV, and reports accuracy / precision / recall / F1,
broken out by difficulty set ("borderline" vs "easy_control").

Usage:
  python evaluation/evaluate.py RUNS_DIR [--labels CSV] [--manifest CSV] [--out-dir DIR]

  RUNS_DIR     directory containing <variant_id>/adjudication.json, e.g.
               experiments/AVA_claude_expr/runs
  --labels     ground-truth CSV (default: ../data/ava_evaluation_variants_LABELED.csv)
               columns: variant_id, chrom, pos, ref, alt, vaf, ad_ref, ad_alt,
               depth, label (True/False), set
  --manifest   optional CSV with a variant_id column; only those variants are
               scored (e.g. the 70-variant subset used for each gemma4 seed run)
  --out-dir    where to write outputs (default: the parent of RUNS_DIR)

Each adjudication.json holds "verdict": "real"|"artifact", "p_real", "confidence",
either at the top level or nested under a "verdict_object" key (both schemas
appear across experiments; this script accepts either).

Outputs:
  scored_variants.csv  -- per-variant truth vs. prediction table
  metrics.json          -- machine-readable summary metrics
  metrics.txt           -- human-readable summary
"""

import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_LABELED_CSV = HERE / ".." / "data" / "ava_evaluation_variants_LABELED.csv"


def load_ground_truth(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def load_prediction(runs_dir, variant_id):
    """Return (verdict, p_real, confidence) or (None, None, None) if missing/invalid."""
    adj_path = runs_dir / variant_id / "adjudication.json"
    if not adj_path.is_file():
        return None, None, None
    try:
        d = json.loads(adj_path.read_text())
        # Two schemas appear across experiments: claude_expr nests fields under
        # "verdict_object"; the others put verdict/p_real/confidence at the top level.
        vo = d["verdict_object"] if "verdict_object" in d else d
        verdict = str(vo.get("verdict", "")).strip().lower()
        if verdict not in ("real", "artifact"):
            return None, None, None
        return verdict, vo.get("p_real"), str(vo.get("confidence", "")).strip().lower()
    except Exception:
        return None, None, None


def compute_metrics(rows):
    """rows: list of dicts with 'truth_label' and 'pred_verdict' in {'real','artifact'}."""
    scored = [r for r in rows if r["pred_verdict"] in ("real", "artifact")]
    n = len(scored)
    tp = sum(1 for r in scored if r["truth_label"] == "real" and r["pred_verdict"] == "real")
    tn = sum(1 for r in scored if r["truth_label"] == "artifact" and r["pred_verdict"] == "artifact")
    fp = sum(1 for r in scored if r["truth_label"] == "artifact" and r["pred_verdict"] == "real")
    fn = sum(1 for r in scored if r["truth_label"] == "real" and r["pred_verdict"] == "artifact")

    accuracy = (tp + tn) / n if n else float("nan")
    precision = tp / (tp + fp) if (tp + fp) else float("nan")
    recall = tp / (tp + fn) if (tp + fn) else float("nan")
    f1 = (2 * precision * recall / (precision + recall)
          if (precision + recall) else float("nan"))
    specificity = tn / (tn + fp) if (tn + fp) else float("nan")

    return {
        "n_scored": n,
        "n_total": len(rows),
        "n_unscoreable": len(rows) - n,
        "tp": tp, "tn": tn, "fp": fp, "fn": fn,
        "accuracy": accuracy,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "specificity": specificity,
    }


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__.split("Usage:")[0].strip())
    ap.add_argument("runs_dir", type=Path,
                    help="directory containing <variant_id>/adjudication.json")
    ap.add_argument("--labels", type=Path, default=DEFAULT_LABELED_CSV,
                    help="ground-truth labeled CSV (default: %(default)s)")
    ap.add_argument("--manifest", type=Path, default=None,
                    help="CSV with a variant_id column; score only these variants")
    ap.add_argument("--out-dir", type=Path, default=None,
                    help="output directory (default: parent of RUNS_DIR)")
    return ap.parse_args()


def main():
    args = parse_args()
    runs_dir = args.runs_dir.resolve()
    out_dir = (args.out_dir or runs_dir.parent).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    out_scored_csv = out_dir / "scored_variants.csv"
    out_metrics_json = out_dir / "metrics.json"
    out_metrics_txt = out_dir / "metrics.txt"

    if not runs_dir.is_dir():
        raise SystemExit(f"runs_dir not found: {runs_dir}")

    truth_rows = load_ground_truth(args.labels)
    if args.manifest:
        keep = {r["variant_id"] for r in load_ground_truth(args.manifest)}
        missing = keep - {r["variant_id"] for r in truth_rows}
        if missing:
            raise SystemExit(f"{len(missing)} manifest variants not in labels, e.g. {sorted(missing)[:3]}")
        truth_rows = [r for r in truth_rows if r["variant_id"] in keep]

    scored_rows = []
    for r in truth_rows:
        vid = r["variant_id"]
        truth_label = "real" if r["label"].strip() == "True" else "artifact"
        verdict, p_real, confidence = load_prediction(runs_dir, vid)
        scored_rows.append({
            "variant_id": vid,
            "chrom": r["chrom"], "pos": r["pos"], "ref": r["ref"], "alt": r["alt"],
            "set": r["set"],
            "true_vaf": r["vaf"], "true_depth": r["depth"],
            "truth_label": truth_label,
            "pred_verdict": verdict,
            "pred_p_real": p_real,
            "pred_confidence": confidence,
            "correct": (verdict == truth_label) if verdict in ("real", "artifact") else None,
        })

    # Write per-variant scored table
    fieldnames = ["variant_id", "chrom", "pos", "ref", "alt", "set",
                  "true_vaf", "true_depth", "truth_label",
                  "pred_verdict", "pred_p_real", "pred_confidence", "correct"]
    with open(out_scored_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(scored_rows)

    overall = compute_metrics(scored_rows)
    borderline = compute_metrics([r for r in scored_rows if r["set"] == "borderline"])
    easy = compute_metrics([r for r in scored_rows if r["set"] == "easy_control"])

    metrics = {
        "overall": overall,
        "borderline": borderline,
        "easy_control": easy,
    }

    unscoreable_ids = [r["variant_id"] for r in scored_rows if r["pred_verdict"] not in ("real", "artifact")]

    with open(out_metrics_json, "w") as fh:
        json.dump({**metrics, "unscoreable_variant_ids": unscoreable_ids}, fh, indent=2)

    def fmt(x):
        return f"{x:.4f}" if isinstance(x, float) else str(x)

    lines = []
    lines.append("Variant adjudication evaluation")
    lines.append("=" * 40)
    lines.append("")
    for name, m in (("OVERALL", overall),
                    (f"BORDERLINE (n={borderline['n_total']})", borderline),
                    (f"EASY_CONTROL (n={easy['n_total']})", easy)):
        lines.append(f"--- {name} ---")
        lines.append(f"  scored:        {m['n_scored']} / {m['n_total']}  (unscoreable: {m['n_unscoreable']})")
        lines.append(f"  accuracy:      {fmt(m['accuracy'])}")
        lines.append(f"  precision:     {fmt(m['precision'])}")
        lines.append(f"  recall:        {fmt(m['recall'])}")
        lines.append(f"  f1:            {fmt(m['f1'])}")
        lines.append(f"  specificity:   {fmt(m['specificity'])}")
        lines.append(f"  TP={m['tp']}  TN={m['tn']}  FP={m['fp']}  FN={m['fn']}")
        lines.append("")

    lines.append(f"False negatives (truth=real, predicted=artifact) on BORDERLINE set: {borderline['fn']}")
    lines.append(f"False negatives (truth=real, predicted=artifact) on EASY_CONTROL set: {easy['fn']}")
    lines.append(f"False negatives (truth=real, predicted=artifact) OVERALL: {overall['fn']}")

    if unscoreable_ids:
        lines.append("")
        lines.append(f"Unscoreable variants (missing/invalid prediction): {unscoreable_ids}")

    with open(out_metrics_txt, "w") as fh:
        fh.write("\n".join(lines) + "\n")

    print("\n".join(lines))
    print()
    print(f"Wrote: {out_scored_csv.name}, {out_metrics_json.name}, {out_metrics_txt.name}")


if __name__ == "__main__":
    main()
