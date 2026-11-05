#!/usr/bin/env python3
"""Orchestrator helper: fill the sub-agent prompt template once per variant.

Reads the blinded CSV (outside the sub-agent workspace) and the shared template,
writes one _task.txt per variant into runs/<variant_id>/ inside the workspace.
Each file contains ONLY that variant's locus + instructions -- no labels, no list.
"""
import csv
import pathlib
import sys

SEED = pathlib.Path("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2")
WS = SEED / "variant_review_poc"
TEMPLATE = (WS / "scripts" / "subagent_prompt_template.txt").read_text()
CSV_PATH = SEED / "review_run" / "sample340_blinded.csv"
RUNS = WS / "runs"

PLACEHOLDERS = [
    "{workdir}", "{evidence_path}", "{adjudication_path}",
    "{variant_id}", "{chrom}", "{pos}", "{ref}", "{alt}",
]

rows = list(csv.DictReader(CSV_PATH.open()))
if len(rows) != 340:
    sys.exit(f"expected 340 rows, got {len(rows)}")

seen = set()
for r in rows:
    vid = r["variant_id"].strip()
    if vid in seen:
        sys.exit(f"duplicate variant_id {vid}")
    seen.add(vid)
    workdir = RUNS / vid
    filled = (
        TEMPLATE
        .replace("{workdir}", str(workdir))
        .replace("{evidence_path}", str(workdir / "evidence.json"))
        .replace("{adjudication_path}", str(workdir / "adjudication.json"))
        .replace("{variant_id}", vid)
        .replace("{chrom}", r["chrom"].strip())
        .replace("{pos}", r["pos"].strip())
        .replace("{ref}", r["ref"].strip())
        .replace("{alt}", r["alt"].strip())
    )
    if "{" in filled.replace("{workdir}", "", 0):  # cheap sanity below
        pass
    for ph in PLACEHOLDERS:
        if ph in filled:
            sys.exit(f"unsubstituted placeholder {ph} in {vid}")
    if vid not in filled:
        sys.exit(f"variant_id missing from task file {vid}")
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / "_task.txt").write_text(filled)

print(f"wrote {len(rows)} task files under {RUNS}")