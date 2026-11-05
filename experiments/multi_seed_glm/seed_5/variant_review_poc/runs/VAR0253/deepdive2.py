#!/usr/bin/env python
"""VAR0253 deep-dive pass 2:
  A. Infer reference sequence over chr21:13115611-13115711 from majority pileup of
     the NORMAL, then find every position where a minority base is G while ref is T
     (candidate 'T>G-like' error/variant spots) in tumor and normal.
  B. At the locus itself, tabulate base-called by strand x MQ bucket (MQ<30 vs >=30)
     in both samples: are the G calls confined to a specific low-MQ forward subset?
  C. Fragment/overlap check: any read pairs where BOTH segments overlap the locus?
"""
import sys, json
from collections import defaultdict
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr21", 13115661
POS0 = POS1 - 1
W0, W1 = POS0 - 50, POS0 + 50

def collect(bam):
    win = defaultdict(lambda: defaultdict(int))
    per_read = []  # locus-level detail: strand, MQ bucket, base
    both_seg_overlap = defaultdict(int)
    for col in bam.pileup(CHROM, W0, W1 + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p == POS0:
            names_at_locus = defaultdict(int)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            if p == POS0:
                win[p][b] += 1
                per_read.append(dict(name=aln.query_name, base=b,
                                     rev=bool(aln.is_reverse), mapq=int(aln.mapping_quality)))
                names_at_locus[aln.query_name] += 1
            else:
                win[p][b] += 1
        if p == POS0:
            for name, c in names_at_locus.items():
                if c > 1:
                    both_seg_overlap[name] = c
    return dict(win=win, per_read=per_read, both=both_seg_overlap)

tn = bam_access.open_tumor(); t = collect(tn); tn.close()
bn = bam_access.open_normal(); n = collect(bn); bn.close()

for lab, res in (("TUMOR", t), ("NORMAL", n)):
    win = res["win"]
    # inferred ref per position = plurality base
    ref_infer = {p: max(ws.items(), key=lambda kv: kv[1])[0]
                 for p, ws in win.items() if ws}
    # alt-like minority G calls
    minority = []
    for p in sorted(win):
        ws = win[p]
        tot = sum(ws.values())
        if ref_infer[p] == "T" and ws.get("G", 0) > 0:
            minority.append((p + 1, ws.get("G", 0), tot))
    print(f"== {lab}: positions with minority G on inferred-T ref: {len(minority)}")
    for p, g, tot in minority:
        print(f"   pos {p}: G={g}/{tot}")
    # locus strand x MQ table
    tab = defaultdict(lambda: defaultdict(int))
    for r in res["per_read"]:
        b = "MQ<30" if r["mapq"] < 30 else "MQ>=30"
        tab[(("rev" if r["rev"] else "fwd"), b)][r["base"]] += 1
    print("   locus strand x MQ table:")
    for k in sorted(tab):
        print(f"    {k}: {dict(tab[k])}")
    print(f"   reads with BOTH segments overlapping locus: {len(res['both'])} -> {dict(list(res['both'].items())[:10])}")
    # also report total G calls anywhere in window where plurality is not G
    other = [(p+1, ref_infer[p], ws.get("G", 0), sum(ws.values()))
             for p, ws in sorted(win.items())
             if ref_infer[p] != "G" and ws.get("G", 0) > 0]
    print(f"   all window G-on-non-G-ref spots ({len(other)}):", other)