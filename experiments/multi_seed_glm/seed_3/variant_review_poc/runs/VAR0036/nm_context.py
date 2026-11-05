#!/usr/bin/env python3
# Build a per-position consensus from ref-supporting reads around VAR0036 and list alt-read mismatches.
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr3", 67167174, "C", "A"
P0 = POS - 1
START, END = P0 - 70, P0 + 70

bf = bam_access.open_tumor()
reads = [r for r in bf.fetch(CHROM, START, END)
         if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]

# consensus over +/- 70bp from reads that carry REF at P0
counts = collections.defaultdict(collections.Counter)
for r in reads:
    qpos = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == P0:
            qpos = qp; break
    if qpos is None or r.query_sequence[qpos] != REF:
        continue
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if START <= rp < END:
            counts[rp][r.query_sequence[qp]] += 1
consensus = {rp: (c.most_common(1)[0][0] if c.most_common(1) else None) for rp, c in counts.items()}

alts, refs = [], []
for r in reads:
    qpos = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == P0:
            qpos = qp; break
    if qpos is None:
        continue
    base = r.query_sequence[qpos]
    if base not in (REF, ALT):
        continue
    mms = []
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        c = consensus.get(rp)
        if c and r.query_sequence[qp] != c and rp != P0:
            mms.append({"ref_pos": rp - P0, "observed": r.query_sequence[qp],
                        "ref_consensus": c, "delta": -1 if r.is_reverse else +1,
                        "bq": int(r.query_qualities[qp])})
    key = {"qstart": r.reference_start, "strand": "-" if r.is_reverse else "+",
           "dup": r.is_duplicate, "bq_at_site": int(r.query_qualities[qpos]),
           "mismatches": sorted(mms, key=lambda x: x["ref_pos"])}
    (alts if base == ALT else refs).append(key)

out = {"alt_reads_detail": sorted(alts, key=lambda x: x["qstart"]),
       "ref_reads_with_mismatches": [x for x in refs if x["mismatches"]][:5],
       "n_ref_reads_no_mismatch": sum(1 for x in refs if not x["mismatches"])}
bf.close()
print(json.dumps(out, indent=2))
json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0036/mismatch_context.json", "w"), indent=2)