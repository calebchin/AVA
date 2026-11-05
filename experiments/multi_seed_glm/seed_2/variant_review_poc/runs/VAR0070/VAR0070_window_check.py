"""Scratch check v2: base composition across a window around chr12:78194764 (C>T).
Single windowed fetch with retries; reads only the alignment files via the
read-only bam_access helper.
"""
import os
import sys
import json
import time
from collections import Counter

sys.path.insert(0, os.path.join(
    "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/"
    "seed_2/variant_review_poc", "scripts"))
import bam_access  # noqa: E402

CHROM = "chr12"
POS1 = 78194764  # 1-based
HALF = 10
start0 = POS1 - 1 - HALF
end0 = POS1 - 1 + HALF + 1

out = {"chrom": CHROM, "center_pos_1based": POS1,
       "window_1based": [start0 + 1, end0], "samples": {}}


def fetch_reads(handle, chrom, s, e, tries=4):
    for attempt in range(tries):
        try:
            return [r for r in handle.fetch(chrom, s, e)
                    if not (r.is_unmapped or r.is_duplicate
                            or r.is_secondary or r.is_supplementary
                            or r.is_qcfail)]
        except (OSError, ValueError) as exc:
            print(f"  fetch attempt {attempt + 1} failed: {exc}",
                  file=sys.stderr)
            time.sleep(2)
    raise RuntimeError("fetch failed after retries")


for name in ("tumor", "normal"):
    handle = bam_access.open_tumor() if name == "tumor" else \
        bam_access.open_normal()
    reads = fetch_reads(handle, CHROM, start0, end0)
    per_base = {p: Counter() for p in range(start0, end0)}
    for read in reads:
        for qpos, rp in read.get_aligned_pairs(matches_only=True):
            if rp is not None and rp in per_base:
                per_base[rp][read.query_sequence[qpos]] += 1
    handle.close()
    out["samples"][name] = {
        "n_reads": len(reads),
        "window": {p + 1: dict(c) for p, c in per_base.items()},
    }

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/"
          "seed_2/variant_review_poc/runs/VAR0070/custom_window_check.json",
          "w") as fh:
    json.dump(out, fh, indent=2)

for name, s in out["samples"].items():
    print(f"== {name} (n_reads={s['n_reads']}) ==")
    for p in sorted(s["window"], key=int):
        print(p, s["window"][p])