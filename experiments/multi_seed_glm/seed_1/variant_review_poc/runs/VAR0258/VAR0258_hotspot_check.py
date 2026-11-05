"""Minority-base (consensus-mismatch) scan +/-10bp around VAR0258.

For each position, compares the pileup against that position's own consensus
(majority) base — a sequencing/mapping hotspot shows up as a recurring minority
allele at a neighboring position. Also re-checks the candidate site.
"""
import sys
import json
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")

from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr2", 205905834, "C", "G"
WINDOW = 10


def scan(label, opener):
    fh = opener()
    counter = {p: Counter() for p in range(POS - WINDOW, POS + WINDOW + 1)}
    for col in fh.pileup(CHROM, POS - 1 - WINDOW, POS - 1 + WINDOW + 1,
                         truncate=False, stepper="nofilter",
                         min_base_quality=0, min_mapping_quality=0):
        p = col.reference_pos + 1
        if p not in counter:
            continue
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                continue
            counter[p][r.alignment.query_sequence[r.query_position]] += 1
    fh.close()
    rows = []
    for p in sorted(counter):
        c = counter[p]
        tot = sum(c.values())
        if not tot:
            continue
        consensus, n_cons = c.most_common(1)[0]
        minority = [(b, n) for b, n in c.most_common() if b != consensus and n > 0]
        rows.append({
            "pos_1based": p,
            "consensus": consensus,
            "depth": tot,
            "minority": [{"base": b, "n": n, "frac": round(n / tot, 4)} for b, n in minority],
        })
    return rows


def main():
    report = {"variant_id": "VAR0258", "locus": f"{CHROM}:{POS}", "note":
              "minority = base disagreeing with the position's own consensus (hotspot scan)"}
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        report[label] = scan(label, opener)
        print(f"--- {label} (minority alleles vs consensus) ---")
        for r in report[label]:
            if r["minority"]:
                print(f"pos={r['pos_1based']} consensus={r['consensus']} depth={r['depth']} minority={r['minority']}")
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0258/hotspot_check.json", "w") as f:
        json.dump(report, f, indent=2)


if __name__ == "__main__":
    main()