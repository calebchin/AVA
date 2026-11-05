#!/usr/bin/env python
"""Probe 2 for VAR0087: per-read mismatch positions (from aligned pairs with ref base),
shared-haplotype structure among alt vs ref reads."""
import sys
from collections import defaultdict, Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM = "chr3"
POS0 = 75808337 - 1
WIN = 150

def mism_positions(aln):
    seq = aln.query_sequence.upper()
    out = []
    for qpos, rpos, rb in aln.get_aligned_pairs(matches_only=True, with_seq=True):
        if rpos is None or qpos is None:
            continue
        refb = (rb or "").upper()
        if refb and refb != seq[qpos]:
            out.append((rpos, seq[qpos], refb))
    return out

def run(bam, label):
    alts, refs = [], []
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        mm = mism_positions(aln)
        base_at = None
        for qpos, rpos, rb in aln.get_aligned_pairs(matches_only=True, with_seq=True):
            if rpos == POS0:
                base_at = aln.query_sequence.upper()[qpos]
                break
        rec = dict(base=base_at, mapq=aln.mapping_quality, rev=aln.is_reverse,
                   mism=[(p - POS0, q, r) for p, q, r in mm if p != POS0],
                   start=aln.reference_start)
        if base_at == "A":
            alts.append(rec)
        elif base_at == "G":
            refs.append(rec)
    print(f"== {label}")
    for r in alts:
        print(f"  ALT MQ={r['mapq']} rev={r['rev']} offmm={r['mism']}")
    # how consistent are the alt-read off-locus mismatch positions?
    cnt = Counter()
    for r in alts:
        for p, q, rb in r["mism"]:
            cnt[p] += 1
    print(f"  alt off-locus mismatch position counts (offset:n): {sorted(cnt.items())}")
    nall = len(alts)
    shared = [p for p, c in cnt.items() if c >= max(1, int(0.7 * nall))]
    print(f"  positions present in >=70% of alt reads: {sorted(shared)}")
    refcnt = Counter()
    for r in refs:
        for p, q, rb in r["mism"]:
            refcnt[p] += 1
    print(f"  ref-read off-locus mismatch counts top: {refcnt.most_common(6)}")
    print(f"  n_alt={len(alts)} n_ref={len(refs)}")

bt = bam_access.open_tumor()
run(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
run(bn, "normal"); bn.close()