#!/usr/bin/env python
"""Orchestrator helper: fill the sub-agent prompt template once per variant.

Reads review_run/sample340_blinded.csv + variant_review_poc/scripts/subagent_prompt_template.txt
and writes ONE filled prompt file per variant at
variant_review_poc/runs/<variant_id>/prompt.txt (each agent's own private dir).
No labels exist or are involved anywhere.
"""
import csv, os

SEED = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKSPACE = os.path.join(SEED, "variant_review_poc")
ROWS = os.path.join(SEED, "review_run", "sample340_blinded.csv")
TEMPLATE = open(os.path.join(WORKSPACE, "scripts", "subagent_prompt_template.txt")).read()

n = 0
for row in csv.DictReader(open(ROWS)):
    vid = row["variant_id"].strip()
    workdir = os.path.join(WORKSPACE, "runs", vid)
    os.makedirs(workdir, exist_ok=True)
    prompt = (TEMPLATE
        .replace("{workdir}", workdir)
        .replace("{evidence_path}", os.path.join(workdir, "evidence.json"))
        .replace("{adjudication_path}", os.path.join(workdir, "adjudication.json"))
        .replace("{variant_id}", vid)
        .replace("{chrom}", row["chrom"].strip())
        .replace("{pos}", row["pos"].strip())
        .replace("{ref}", row["ref"].strip())
        .replace("{alt}", row["alt"].strip()))
    with open(os.path.join(workdir, "prompt.txt"), "w") as fh:
        fh.write(prompt)
    n += 1
print(f"wrote {n} prompt files")