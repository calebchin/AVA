#!/usr/bin/env python
"""Orchestrator helper: fill one prompt per variant into its own run folder.

Reads the blinded CSV and the shared template; writes runs/<variant_id>/prompt.txt
containing ONLY that variant's own locus. Never writes any file combining rows.
"""
import csv
import os

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1"
CSV = os.path.join(BASE, "review_run", "sample340_blinded.csv")
TEMPLATE = os.path.join(BASE, "variant_review_poc", "scripts", "subagent_prompt_template.txt")
RUNS = os.path.join(BASE, "variant_review_poc", "runs")

PLACEHOLDERS = [
    "{workdir}", "{evidence_path}", "{adjudication_path}",
    "{variant_id}", "{chrom}", "{pos}", "{ref}", "{alt}",
]


def main():
    with open(TEMPLATE) as f:
        template = f.read()

    rows = []
    with open(CSV, newline="") as f:
        for row in csv.DictReader(f):
            rows.append(row)
    print(f"CSV rows: {len(rows)}")

    for i, row in enumerate(rows, 1):
        vid = row["variant_id"].strip()
        chrom = row["chrom"].strip()
        pos = row["pos"].strip()
        ref = row["ref"].strip()
        alt = row["alt"].strip()
        workdir = os.path.join(RUNS, vid)
        evidence_path = os.path.join(workdir, "evidence.json")
        adjudication_path = os.path.join(workdir, "adjudication.json")

        prompt = template
        for ph, val in (
            ("{workdir}", workdir),
            ("{evidence_path}", evidence_path),
            ("{adjudication_path}", adjudication_path),
            ("{variant_id}", vid),
            ("{chrom}", chrom),
            ("{pos}", pos),
            ("{ref}", ref),
            ("{alt}", alt),
        ):
            prompt = prompt.replace(ph, val)

        leftover = [ph for ph in PLACEHOLDERS if ph in prompt]
        if leftover:
            raise SystemExit(f"{vid}: unsubstituted placeholders {leftover}")

        os.makedirs(workdir, exist_ok=True)
        with open(os.path.join(workdir, "prompt.txt"), "w") as f:
            f.write(prompt)
        if i <= 3 or i == len(rows):
            print(f"wrote {workdir}/prompt.txt  ({vid} {chrom}:{pos} {ref}>{alt})")

    print(f"DONE: {len(rows)} prompt files written under {RUNS}")


if __name__ == "__main__":
    main()