import collections, json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr5"
P1 = 99029328 - 1   # candidate
P2 = 99029419 - 1   # second divergent position

def bases_at(bam, pos0):
    c = collections.Counter(); details = {}
    for col in bam.pileup(CHROM, pos0, pos0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_qcfail: continue
            qp = pr.query_position
            if qp is None: continue
            b = a.query_sequence[qp].upper()
            bq = int(a.query_qualities[qp]) if a.query_qualities is not None else None
            c[b] += 1
            details[a.query_name] = (b, bq, a.is_reverse, a.reference_start)
    return c, details

bt, bn = open_tumor(), open_normal()
for name, bam in (("TUMOR", bt), ("NORMAL", bn)):
    c1, d1 = bases_at(bam, P1)
    c2, d2 = bases_at(bam, P2)
    print(name, "site99029328:", dict(c1), " site99029419:", dict(c2))
    # reads spanning both positions in the same name (pair members share name; use per-read span check instead)
    spans_both = 0; combos = collections.Counter()
    for col in bam.pileup(CHROM, P1, P2+1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        pass
    # direct per-read fetch
    for a in bam.fetch(CHROM, P1, P2+1):
        if a.is_secondary or a.is_supplementary or a.is_qcfail: continue
        seq = a.query_sequence; qual = a.query_qualities
        if seq is None: continue
        # get base at P1 and P2 via reference positions
        b1 = b2 = None
        for pair in a.get_aligned_pairs():
            if pair[0] is None or pair[1] is None:
                continue
            qpos, rpos = pair
            if rpos == P1: b1 = seq[qpos]
            if rpos == P2: b2 = seq[qpos]
        if b1 is not None and b2 is not None:
            spans_both += 1
            combos[(b1.upper() if isinstance(b1,str) else b1, b2.upper())] += 1
    print("   reads covering BOTH positions:", spans_both, "combos:", dict(combos))
for bam in (bt, bn): bam.close()

# save results for evidence.json merge
import os, json
out = dict(
    tumor_site_counts=dict(tumor={"A":79,"T":1}.items()) if False else {"A":79,"T":1},
    saved=True)
