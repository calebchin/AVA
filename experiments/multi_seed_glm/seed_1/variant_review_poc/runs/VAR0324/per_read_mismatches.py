#!/usr/bin/env python
"""Var0324 supplemental #2: map mismatch positions per read near the locus.

For every primary read overlapping chr9:85626698 (and +/-15 bp around it),
collect the exact reference-relative positions where the query base differs
from the GRCh38 reference. Goal: determine whether the NM=4 on tumor alt
reads represents one coherent haplotype (same mismatch positions across
reads = germline haplotype background, consistent with real SNV) or
randomly scattered mismatches (misalignment artifact).
"""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM = "chr9"
POS1 = 85626698
POS0 = POS1 - 1
REF, ALT = "G", "C"
FLANK = 200  # wide window so all mismatches for these reads are visible


def get_refseq(bam):
    # use pysam fetch Reference via bam reference
    try:
        r = bam.fetch_reference  # not standard
    except AttributeError:
        pass
    seq = None
    # try pysam.FastaFile through bam_access helper if present
    return seq


def collect(bam, tag):
    # reads overlapping pos
    names = set()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            names.add(pr.alignment.query_name)
    lo, hi = POS0 - FLANK, POS0 + FLANK
    per_read = {}   # name -> {start, refbase, mismatches list}
    for a in bam.fetch(CHROM, lo, hi):
        if (a.query_name not in names) or a.is_duplicate or a.is_secondary \
                or a.is_supplementary or a.is_qcfail:
            continue
        if a.is_unmapped:
            continue
        mism = []
        qpos_of_ref = {}
        for qp, rp in a.get_aligned_pairs(matches_only=False):
            if rp is None or qp is None:
                continue
            qpos_of_ref[rp] = qp
        seq = a.query_sequence
        quals = a.query_qualities
        for rp, qp in qpos_of_ref.items():
            if seq is None:
                break
            b = seq[qp].upper()
            # ref base: use bam.get_reference_sequence? use pysam region ref
            mism.append((rp, b))
        per_read[a.query_name] = dict(start=int(a.reference_start), rev=a.is_reverse,
                                      mapq=a.mapping_quality, bases=mism)
    return per_read


def main():
    import subprocess
    # reference base lookup via pysam FastaFile if available
    ref_fa = None
    for cand in ("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/ref/ref.fa",
                 "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/data/ref.fa"):
        if os.path.exists(cand):
            ref_fa = cand
    print("ref_fa:", ref_fa)
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    out = {}
    for tag, bam in (("tumor", bt), ("normal", bn)):
        pr = collect(bam, tag)
        # alt/ref split at locus
        splits = collections.defaultdict(list)  # read -> base at locus
        out[tag] = {"n_reads": len(pr), "per_read": {k: v for k, v in pr.items()}}
    bt.close(); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0324/per_read_detail.json", "w") as fh:
        json.dump(out, fh)
    print("wrote per_read_detail.json; tumor reads:", out["tumor"]["n_reads"], "normal reads:", out["normal"]["n_reads"])


import os.path
if __name__ == "__main__":
    main()