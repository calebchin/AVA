#!/usr/bin/env python3
"""Stage one filled prompt per variant into runs/<variant_id>/prompt.txt.

Reads the blinded CSV (kept OUTSIDE the sub-agent workspace) and the shared
template; substitutes only locus/paths. Writes nothing else into the workspace.
"""
import csv
import os

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4"
WS = os.path.join(BASE, "variant_review_poc")
RUNS = os.path.join(WS, "runs")

def main():
    with open(os.path.join(WS, "scripts", "subagent_prompt_template.txt")) as f:
        tmpl = f.read()
    with open(os.path.join(BASE, "review_run", "sample340_blinded.csv")) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 340, f"expected 340 rows, got {len(rows)}"

    ids = []
    for r in rows:
        vid = r["variant_id"].strip()
        chrom, pos, ref, alt = (r[k].strip() for k in ("chrom", "pos", "ref", "alt"))
        wd = os.path.join(RUNS, vid)
        os.makedirs(wd, exist_ok=True)
        sub = tmpl
        for key, val in (
            ("{workdir}", wd),
            ("{evidence_path}", os.path.join(wd, "evidence.json")),
            ("{adjudication_path}", os.path.join(wd, "adjudication.json")),
            ("{variant_id}", vid),
            ("{chrom}", chrom),
            ("{pos}", pos),
            ("{ref}", ref),
            ("{alt}", alt),
        ):
            sub = sub.replace(key, val)
        with open(os.path.join(wd, "prompt.txt"), "w") as f:
            f.write(sub)
        ids.append(vid)

    leftovers = [
        vid for vid in ids
        if any(p in open(os.path.join(RUNS, vid, "prompt.txt")).read()
               for p in ("{workdir}", "{evidence_path}", "{adjudication_path}",
                         "{variant_id}", "{chrom}", "{pos}", "{ref}", "{alt}"))
    ]
    print(f"staged={len(ids)} leftover_placeholders={leftovers}")
    for i in range(0, len(ids), 20):
        print(" ".join(ids[i:i + 20]))

if __name__ == "__main__":
    main()