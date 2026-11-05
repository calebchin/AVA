#!/usr/bin/env python
"""VAR0131 molecule-level check: mates of alt reads + read-B mismatch anatomy."""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr10", 128607929, "C", "T"
POS0 = POS1 - 1

def mate_calls(bam, qnames):
    """For each primary read overlapping POS0 whose name is in qnames, report call at POS0."""
    out = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.query_name not in qnames:
            continue
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qs = aln.query_sequence
        quals = aln.query_qualities
        base = bq = None
        qpos = None
        for pairs in aln.get_aligned_pairs(with_seq=True):
            if pairs[1] == POS0 and pairs[0] is not None:
                qpos = pairs[0]
                if qs is not None:
                    base = qs[qpos].upper()
                    bq = int(quals[qpos]) if quals is not None else None
        out.append(dict(qname=aln.query_name, is_read1=aln.is_read1, is_read2=aln.is_read2,
                        strand=("-" if aln.is_reverse else "+"), base=base, bq=bq,
                        mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start),
                        ref_end=int(aln.reference_end), covers=qpos is not None))
    return out

def readB_mismatches(bam, qname):
    for aln in bam.fetch(CHROM, POS0 - 60, POS0 + 60):
        if aln.query_name != qname:
            continue
        if aln.is_secondary or aln.is_supplementary:
            continue
        mm = []
        for pairs in aln.get_aligned_pairs(with_seq=True):
            qp, rp, rb = pairs
            if rp is None or qp is None or rb is None:
                continue
            qb = aln.query_sequence[qp].upper()
            if rb.upper() != qb:
                mm.append(dict(pos=rp + 1, ref=rb.upper(), read=qb,
                               bq=int(aln.query_qualities[qp]) if aln.query_qualities else None))
        return dict(qname=qname, nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                    q_len=aln.query_length, ref_span=(int(aln.reference_start), int(aln.reference_end)),
                    mismatches=mm)
    return None

bt = bam_access.open_tumor()
alt_names = {"K00139:315:HKKFGBBXX:1:2115:24243:14484", "K00139:315:HKKFGBBXX:5:1120:12875:8401"}
print("== All primary reads at locus with these qnames (self + mates):")
selfs = mate_calls(bt, alt_names)
for r in selfs:
    print("  ", json.dumps(r))
print("\n== read-B mismatch anatomy:")
print(json.dumps(readB_mismatches(bt, "K00139:315:HKKFGBBXX:5:1120:12875:8401"), indent=1))
print("\n== read-A mismatch anatomy:")
print(json.dumps(readB_mismatches(bt, "K00139:315:HKKFGBBXX:1:2115:24243:14484"), indent=1))
# how many total reads overlapping in tumor around locus (for fragment overlap context)
n_frag = []
for aln in bt.fetch(CHROM, POS0, POS0 + 1):
    if not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate):
        n_frag.append((aln.query_name, aln.is_read1, aln.is_proper_pair))
names = set(x[0] for x in n_frag)
print(f"\ntumor fragments overlapping locus: {len(names)} reads")
bt.close()