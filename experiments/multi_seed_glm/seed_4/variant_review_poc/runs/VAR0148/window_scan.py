#!/usr/bin/env python
"""VAR0148 extra view: +/-60bp error profile split by read strand.
Counts, for each covered position, mismatches to the consensus (per strand).
Determines whether C>T (or any) errors recur across the window on forward reads
(damage/FFPE profile) or are localized at the candidate site."""
import sys, collections, math
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr13", 110954574
W = 60
POS0, POSN = POS1 - 1 - W, POS1 - 1 + W

def scan(bam, tag):
    cols = {}
    cols_rev = {}
    for col in bam.pileup(CHROM, POS0, POSN + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        fwd = collections.Counter(); rev = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            if aln.is_reverse: rev[b] += 1
            else: fwd[b] += 1
        cols[p] = fwd; cols_rev[p] = rev
    print(f"== {tag}: per-position consensus and non-consensus, split by strand ==")
    refseq = {}
    for p in sorted(cols):
        f, r = cols[p], cols_rev[p]
        cf = f.most_common(1)[0][0] if f else None
        cr = r.most_common(1)[0][0] if r else None
        cons = cf if (f and (not r or f.total() >= r.total())) else (cr if r else None)
        refseq[p] = cons
        tf = f.total(); tr = r.total()
        mism_f = tf - f[cons]; mism_r = tr - r[cons]
        detail_f = dict(f - collections.Counter({cons: f[cons]})) if f else {}
        detail_r = dict(r - collections.Counter({cons: r[cons]})) if r else {}
        if p in range(POS1-6, POS1+7) or mism_f + mism_r > 0:
            print(f" {p+1}: cons={cons} F={tf}({dict(f)}) R={tr}({dict(r)})"
                  + (f"  mismF={mism_f}{detail_f} mismR={mism_r}{detail_r}" if mism_f+mism_r else ""))
    # C>T profile: for each ref-C position, count T errors fwd vs rev
    ct_f = ct_r = n_C_f = n_C_r = 0
    for p in sorted(cols):
        cons = refseq[p]
        if cons == "C":
            ct_f += cols[p]["T"]; n_C_f += cols[p].total()
            ct_r += cols_rev[p]["T"]; n_C_r += cols_rev[p].total()
    print(f" C-positions in window: fwd C-obs={n_C_f} fwd C->T={ct_f} ({ct_f/max(n_C_f,1):.4f}); "
          f"rev C-obs={n_C_r} rev C->T={ct_r} ({ct_r/max(n_C_r,1):.4f})")

bt = bam_access.open_tumor(); scan(bt, "TUMOR"); bt.close()
bn = bam_access.open_normal(); scan(bn, "NORMAL"); bn.close()
