#!/usr/bin/env python
"""Window scan for VAR0290: per-column consensus across +-30bp of chr2:240185712
(tumor and normal), counting A-column -> G reads and their end-distance, to
estimate the local end-biased G-error background on an A consensus."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr2", 240185712
LO, HI = POS1 - 1 - 30, POS1 - 1 + 30  # 0-based span

def scan(bam):
    cols = {}
    for col in bam.pileup(CHROM, LO, HI, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cnt = collections.Counter()
        g_ends = []
        for pr in col.pileups:
            aln, qp = pr.alignment, pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else 0
            qlen = aln.query_length or len(aln.query_sequence)
            cnt[(b, bq)] += 1
            if b == "G":
                g_ends.append(min(qp, qlen - 1 - qp))
        cons = collections.Counter()
        for (b, bq), n in cnt.items():
            cons[b] += n
        ref_base = cons.most_common(1)[0][0]
        cols[p + 1] = dict(consensus=ref_base,
                           total=sum(cons.values()),
                           counts=dict(cons),
                           g_reads=len(g_ends),
                           g_end_dist_med=sorted(g_ends)[len(g_ends)//2] if g_ends else None)
    return cols

for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    cols = scan(bam)
    bam.close()
    print(f"=== {sample} ===")
    a_cols = {p: c for p, c in cols.items() if c["consensus"] == "A"}
    print("A-consensus columns:", len(a_cols))
    for p, c in sorted(a_cols.items()):
        g = c["counts"].get("G", 0)
        print(f"{p} total={c['total']} {dict(c['counts'])} gEnds={c['g_end_dist_med']}")