#!/usr/bin/env python
"""VAR0085 sanity dump: raw 31bp query slices of all reads at the locus,
NM tags, strand, cigar -- to test whether flank-mismatch counts are real."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS1, POS0 = "chr10", 39329718, 39329717
print("pysam", pysam.__version__)
bam = bam_access.open_tumor()
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = -1
        try:
            md = str(aln.get_tag("MD"))[:60]
        except KeyError:
            md = "-"
        qpos = pr.query_position
        s = aln.query_sequence or ""
        lo = max(0, qpos - 15)
        hi = min(len(s), qpos + 16)
        print(f"{aln.query_name[:10]} strand={'R' if aln.is_reverse else 'F'} mapq={aln.mapping_quality} "
              f"nm={nm} qpos={qpos} len={len(s)} start={aln.reference_start+1} "
              f"base={s[qpos] if 0<=qpos<len(s) else '?'} cig={aln.cigarstring[:20]} md={md}")
        print("    slice:", s[lo:hi])
bam.close()