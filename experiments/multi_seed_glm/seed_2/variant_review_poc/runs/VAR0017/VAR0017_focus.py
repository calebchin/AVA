#!/usr/bin/env python
"""Focused look: raw bases + CIGARs around the site, both samples."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
from collections import Counter

LO, HI = 21192490, 21192512   # 1-based
SITE = 21192501
POS0 = SITE - 1


def cigars_with_indel(cig):
    ops = set(op for op, _ in cig) if cig else set()
    return sorted(o for o in ops if o in (1, 2, 4, 5))


def run(tag, opener):
    bam = opener()
    print(f"===== {tag.upper()} =====")
    hist = {p: Counter() for p in range(LO, HI + 1)}
    covered = []
    for aln in bam.fetch("chr13", LO - 1, HI):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if not (aln.reference_start <= POS0 < (aln.reference_end or 0)):
            continue
        cig = aln.cigartuples
        indels = cigars_with_indel(cig)
        # aligned bases over the window
        seq = aln.query_sequence
        quals = aln.query_qualities
        bases_at = {}
        has_indel_near = False
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if LO <= rp + 1 <= HI:
                bases_at[rp + 1] = (seq[qp].upper(), int(quals[qp]) if quals is not None else None)
        # detect I/D within LO-5..HI
        refp = aln.reference_start
        qpos = 0
        for op, l in cig or []:
            if op == 0:
                refp += l; qpos += l
            elif op in (2, 3):
                if LO - 5 <= refp <= HI:
                    has_indel_near = True
                refp += l
            elif op == 1:
                if LO - 5 <= refp <= HI:
                    has_indel_near = True
                qpos += l
            elif op == 4:
                qpos += l
            else:
                try:
                    nmv = int(aln.get_tag("NM"))
                except KeyError:
                    nmv = None
        covered.append(dict(qname=aln.query_name, rev=aln.is_reverse, mq=aln.mapping_quality,
                            bases=bases_at, indel_near=has_indel_near, cig=str(cig)))
        for p, (b, q) in bases_at.items():
            hist[p][b] += 1
    bam.close()

    print("position histograms (ref-consensus order):")
    for p in range(LO, HI + 1):
        h = hist[p]
        if h:
            print(f"  {p}: " + " ".join(f"{b}:{n}" for b, n in h.most_common()))
    # reads pattern at the two key positions
    pat = Counter()
    alt_reads = []
    for r in covered:
        t = r["bases"].get(21192500, ("-", None))[0]
        s = r["bases"].get(21192501, ("-", None))[0]
        pat[(t, s)] += 1
        if s == "G":
            alt_reads.append(r)
    print("patterns at (21192500,21192501):", dict(pat))
    for r in alt_reads:
        seqs = " ".join(f"{p}{r['bases'][p][0]}" for p in sorted(r["bases"]) if 21192494 <= p <= 21192508)
        print(f"  ALTREAD {r['qname']} rev={r['rev']} MQ={r['mq']} indelNear={r['indel_near']} cig={r['cig']}")
        print(f"    bases 21192494-21192508: {seqs}")


run("tumor", bam_access.open_tumor)
run("normal", bam_access.open_normal)