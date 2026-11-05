#!/usr/bin/env python
"""VAR0094 extra view: minor-error landscape over a +/-200bp window (tumor only).

Question it answers: at how many OTHER positions in the neighborhood do reads show
low-frequency consensus-deviant bases (VAF 1-5%), especially near read ends / on
one strand? If tail-strand errors happen commonly here, the 3 alt reads at the
candidate locus look like the same systemic tail-error signature; if the candidate
is the ONLY such position, its 3 alt reads stand alone.
"""
import sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr3", 10018523
HALF = 200

bt = bam_access.open_tumor()
cols = []
for col in bt.pileup(CHROM, POS1 - 1 - HALF, POS1 - 1 + HALF + 1, truncate=True,
                     stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                     ignore_overlaps=False):
    pos0 = col.reference_pos
    if abs(pos0 - (POS1 - 1)) > HALF:
        continue
    per_pos = []
    for pr in col.pileups:
        aln = pr.alignment
        qp = pr.query_position
        if qp is None or aln.query_sequence is None:
            continue
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
        ed = min(qp, (aln.query_length or len(aln.query_sequence)) - 1 - qp)
        per_pos.append(dict(b=aln.query_sequence[qp].upper(), bq=bq,
                            rev=bool(aln.is_reverse), ed=ed, mq=int(aln.mapping_quality)))
    if len(per_pos) < 20:
        continue
    counts = Counter(r["b"] for r in per_pos)
    cons, n_cons = counts.most_common(1)[0]
    depth = len(per_pos)
    minors = [r for r in per_pos if r["b"] != cons]
    n_minor = len(minors)
    if pos0 == POS1 - 1 or (1 <= n_minor and n_minor / max(n_cons, 1) <= 0.10 and n_minor >= 2):
        alt_ed = [r["ed"] for r in minors]
        alt_rev = sum(1 for r in minors if r["rev"])
        alt_bq = [r["bq"] for r in minors if r["bq"] is not None]
        cols.append(dict(pos=pos0 + 1, offset=pos0 + 1 - POS1, ref=cons, depth=depth,
                         ref_n=n_cons, minor_n=n_minor, minor_bases=dict(Counter(r["b"] for r in minors)),
                         minor_vaf=round(n_minor / depth, 4),
                         minor_rev=alt_rev, minor_fwd=n_minor - alt_rev,
                         minor_ed_le7=sum(1 for e in alt_ed if e is not None and e <= 7),
                         minor_bq_min=min(alt_bq) if alt_bq else None,
                         minor_bq_med=st.median(alt_bq) if alt_bq else None,
                         is_candidate=(pos0 == POS1 - 1)))
bt.close()

print(json.dumps(cols, indent=2) if False else None)
import json
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0094/window_scan.json", "w") as fh:
    json.dump(cols, fh, indent=2)
for c in cols:
    print(f"pos={c['pos']}(+{c['offset']}) ref={c['ref']} dp={c['depth']} minor={c['minor_vaf']:.3f} "
          f"bases={c['minor_bases']} rev={c['minor_rev']} fwd={c['minor_fwd']} ed<=7={c['minor_ed_le7']} "
          f"bq_min={c['minor_bq_min']} cand={c['is_candidate']}")