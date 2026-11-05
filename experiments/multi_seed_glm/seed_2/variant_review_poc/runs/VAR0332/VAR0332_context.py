#!/usr/bin/env python
"""Second custom probe: local-column consensus + forward-strand C-position error
pattern around VAR0332; plus alt-read mismatch locations (near-end?)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr17", 72568375
W = 40

def probe(bam, tag):
    # per-column base counts
    cols = {}
    for p in range(POS0 - W, POS0 + W + 1):
        cols[p] = collections.Counter()
    for r in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.query_sequence is None:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp in cols:
                cols[rp][r.query_sequence[qp].upper()] += 1
    cons = {}
    for p in sorted(cols):
        c = cols[p].most_common(1)[0][0]
        cons[p] = c
    # count non-consensus forward-strand calls
    mism_fwd = collections.Counter()
    mism_rev = collections.Counter()
    tot_cons_fwd = tot_cons_rev = 0
    for r in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if r.query_sequence is None:
            continue
        qpos_end = r.query_length
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp not in cons:
                continue
            b = r.query_sequence[qp].upper()
            bq = r.query_qualities[qp] if r.query_qualities else 0
            if bq < 30:
                continue
            d_end = min(qp, qpos_end - 1 - qp)
            if b != cons[rp]:
                (mism_rev if r.is_reverse else mism_fwd)[(cons[rp], b, d_end < 10)] += 1
            else:
                if r.is_reverse:
                    tot_cons_rev += 1
                else:
                    tot_cons_fwd += 1
    print(f"== {tag} == consensus at site: {cons[POS0]}")
    print("  fwd consensus calls:", tot_cons_fwd, " mism(q>=30):", dict(mism_fwd))
    print("  rev consensus calls:", tot_cons_rev, " mism(q>=30):", dict(mism_rev))

    # alt reads: where are the extra mismatches relative to read ends?
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        qp = rp = None
        for a, b in r.get_aligned_pairs(matches_only=True):
            if b == POS0:
                qp, rp = a, b
        if qp is None or r.query_sequence[qp].upper() != "T":
            continue
        cons_ok = 0
        bad = []
        for a, b in r.get_aligned_pairs(matches_only=True):
            if b not in cons:
                continue
            bb = r.query_sequence[a].upper()
            bq = r.query_qualities[a] if r.query_qualities else 0
            de = min(a, r.query_length - 1 - a)
            if bb != cons[b]:
                bad.append((b - POS0, de, bb, cons[b], bq))
        print(f"  ALT read {r.query_name[-15:]} len={r.query_length} alt_qpos={qp} d_end={min(qp, r.query_length-1-qp)} mismatches(rel_pos,d_end,b,cons,bq): {bad}")

probe(bam_access.open_tumor(), "TUMOR")
probe(bam_access.open_normal(), "NORMAL")