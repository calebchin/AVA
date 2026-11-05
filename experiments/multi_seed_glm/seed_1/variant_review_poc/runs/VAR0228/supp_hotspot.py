#!/usr/bin/env python
"""VAR0228 supplemental 2: detail the mismatch hotspot at 17037897 (and any other
window columns with multiple alt-base observations) — consensus base, supporting
counts, strand, MQ/BQ. Uses only the two alignment files via bam_access.
"""
import argparse, json, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

ap = argparse.ArgumentParser()
ap.add_argument("--chrom", required=True)
ap.add_argument("--focus", required=True, type=int)
ap.add_argument("--out", required=True)
a = ap.parse_args()
p0 = a.focus - 1

out = {"focus": a.focus}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    counts = {}
    for col in bam.pileup(a.chrom, p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos != p0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            b = aln.query_sequence[qpos].upper()
            counts.setdefault(b, []).append(dict(
                mapq=aln.mapping_quality,
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
                rev=aln.is_reverse))
    cons = max(counts, key=lambda b: len(counts[b]))
    out[tag] = dict(consensus=cons,
                    counts={b: dict(n=len(v), fwd=sum(1 for x in v if not x["rev"]),
                                    rev=sum(1 for x in v if x["rev"]),
                                    mq_med=(sorted(x["mapq"] for x in v)[len(v)//2]),
                                    bq_min=min(x["bq"] for x in v if x["bq"] is not None))
                            for b, v in counts.items()})
    # also list the non-consensus reads fully
    rows = []
    for b, v in counts.items():
        if b == cons:
            continue
        for x in v:
            rows.append(dict(base=b, mapq=x["mapq"], bq=x["bq"], rev=x["rev"]))
    out[tag]["nonconsensus_rows"] = rows
    bam.close()

with open(a.out, "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))