#!/usr/bin/env python
"""Compare cycle-position / offset distribution of ref vs alt reads at VAR0167 site."""
import sys, statistics as st
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS0, REF, ALT = "chr10", 132378891, "T", "C"

def sample(opener, tag):
    reads = []
    for col in opener().pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            ql = a.query_length or len(a.query_sequence)
            reads.append(dict(base=a.query_sequence[q].upper(),
                              bq=a.query_qualities[q] if a.query_qualities is not None else 0,
                              mapq=int(a.mapping_quality), strand="-" if a.is_reverse else "+",
                              dist_from_start=q, dist_from_end=ql - 1 - q,
                              start=int(a.reference_start)))
    ref = [r for r in reads if r["base"] == REF]
    alt = [r for r in reads if r["base"] == ALT]
    print(f"== {tag}")
    def ds(rs, k, name):
        v = sorted(r[k] for r in rs)
        q = lambda p: v[min(len(v)-1, int(p*len(v)))]
        print(f"  {name} n={len(v)} min={v[0]} q25={q(0)} q50={q(.5)} q75={q(.75)} max={v[-1]} "
              f"frac<=30: {sum(1 for x in v if x<=30)/len(v):.2f}")
    ds(ref, "dist_from_start", "REF dist from fragment start")
    ds(ref, "dist_from_end", "REF  dist from read end")
    ds(alt, "dist_from_start", "ALT dist from fragment start")
    ds(alt, "dist_from_end", "ALT  dist from read end")
    print("  ALT rows: dist_start/dist_end/bq/mq/strand:",
          [(r['dist_from_start'], r['dist_from_end'], r['bq'], r['mapq'], r['strand']) for r in alt])

sample(bam_access.open_tumor, "TUMOR")
sample(bam_access.open_normal, "NORMAL")