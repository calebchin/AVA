#!/usr/bin/env python
"""Debug: full mismatch context of the 2 alt reads at chr4:66898924 G>A."""
import sys, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr4", 66898924 - 1
NAMES = ["K00139:315:HKKFGBBXX:7:2120:13220:33928",
         "K00139:315:HKKFGBBXX:1:1114:17270:31203"]

bam = bam_access.open_tumor()
# consensus ref at every covered nearby position (majority of primary, non-dup reads)
cons = {}
for col in bam.pileup(CHROM, POS0 - 90, POS0 + 91, truncate=False, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    c = {}
    for pr in col.pileups:
        aln = pr.alignment
        q = pr.query_position
        if q is None or aln.query_sequence is None or aln.is_reverse is None:
            continue
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        c[aln.query_sequence[q].upper()] = c.get(aln.query_sequence[q].upper(), 0) + 1
    if c:
        cons[col.reference_pos] = max(c, key=c.get)

res = []
for aln in bam.fetch(CHROM, POS0 - 100, POS0 + 100):
    if aln.query_name not in NAMES:
        continue
    if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
        continue
    seq = aln.query_sequence
    quals = aln.query_qualities
    pairs = aln.get_aligned_pairs(matches_only=True)
    mm = []
    for (rpos, qpos) in pairs:
        if qpos is None or qpos >= len(seq):
            continue
        qb = seq[qpos].upper()
        rb = cons.get(rpos)
        if rb is None or qb != rb:
            mm.append(dict(off=rpos - POS0, ref=rb, read=qb,
                           bq=(int(quals[qpos]) if quals is not None else None)))
    res.append(dict(name=aln.query_name, rev=bool(aln.is_reverse),
                    r1=bool(aln.is_read1), start=aln.reference_start,
                    qlen=aln.query_length or len(seq),
                    cigar=aln.cigarstring, nm=int(aln.get_tag("NM")),
                    n_pairs=len(pairs), mism=mm))
bam.close()
print(json.dumps(cons.get(POS0), indent=0))
for r in res:
    print(json.dumps(r))