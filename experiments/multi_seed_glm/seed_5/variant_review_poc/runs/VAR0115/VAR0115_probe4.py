#!/usr/bin/env python
"""Probe 4: pileup of the duplicate copy 2 at chr19:55757454 (+/- few bp) for VAR0115."""
import sys, collections, os, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

COPY2_POS1 = 55767455 - 10001  # homologous position of our T
print("copy2 homologous position (1-based):", COPY2_POS1)

def profile(bam, name, pos1):
    pos0 = pos1 - 1
    comp = collections.Counter(); mqs = collections.Counter(); rows = []
    for col in bam.pileup("chr19", pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qp].upper()
            bq = int(a.query_qualities[qp]) if a.query_qualities else None
            # XA check
            xa = a.get_tag("XA") if a.has_tag("XA") else None
            comp[b] += 1
            mqs[int(a.mapping_quality)] += 1
            rows.append(dict(b=b, mq=int(a.mapping_quality), bq=bq,
                             start=int(a.reference_start), strand=("-" if a.is_reverse else "+"),
                             xa=xa, nm=int(a.get_tag("NM")) if a.has_tag("NM") else None))
    print(f"-- {name} chr19:{pos1} base_comp={dict(comp)} mq_hist={dict(sorted(mqs.items()))}")
    for r in rows:
        if r["xa"] is not None or r["mq"] < 35:
            print("    ", r)
    return rows

def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = profile(bam, name, COPY2_POS1)
        bam.close()
        out[name] = rows
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe4_features.json"), "w") as f:
        json.dump(out, f, indent=1)

if __name__ == "__main__":
    main()