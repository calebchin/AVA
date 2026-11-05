#!/usr/bin/env python
"""Direct read probe for VAR0229: print full details of every read carrying ALT at the locus."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0 = "chr3", 97064755
TARGET = "K00139:315:HKKFGBBXX:1:1227:15605:14783"

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    print(f"===== {label} =====")
    # 1) all reads overlapping the locus
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        qpos = aln.get_reference_positions(full_length=True)
        # find index of locus in ref positions
        try:
            idx = qpos.index(POS0)
        except ValueError:
            idx = None
        base = aln.query_sequence[idx] if idx is not None else None
        if base is None:
            continue
        bq = aln.query_qualities[idx] if aln.query_qualities is not None else None
        if base == "A" or aln.query_name == TARGET:
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            cigar = aln.cigarstring
            print(f"{aln.query_name} flag={aln.flag} start={aln.reference_start+1} cigar={cigar} "
                  f"len={aln.query_length} strand={'-' if aln.is_reverse else '+'} "
                  f"locus_base={base} bq={bq} mapq={aln.mapping_quality} nm={nm} "
                  f"clip={aln.cigartuples[0][1] if aln.cigartuples[0][0]==4 else 0},"
                  f"{aln.cigartuples[-1][1] if aln.cigartuples[-1][0]==4 else 0} "
                  f"dup={aln.is_duplicate} sec={aln.is_secondary} supp={aln.is_supplementary} "
                  f"qcflag={aln.is_qcfail} mate_start={aln.next_reference_start+1} "
                  f"tlen={aln.template_length} seq@locus_ctx={aln.query_sequence[max(0,idx-4):idx+5]} "
                  f"qual@locus_ctx={list(aln.query_qualities[max(0,idx-4):idx+5]) if aln.query_qualities else None}")
    bam.close()