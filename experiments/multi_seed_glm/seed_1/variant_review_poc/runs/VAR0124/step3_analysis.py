#!/usr/bin/env python
"""Step-3: does the '+2 companion mismatch' motif (C at variant_pos+2, MD offset
qpos+2) appear in any TUMOR or NORMAL ref/other read at the locus?"""
import re, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr8", 73953148
POS0 = POS1 - 1


def md_mismatch_pairs(md, qpos):
    offs, q = [], 0
    for num, op in re.findall(r"(\d+)([ACGTN]|\^)", md):
        q += int(num)
        if op != "^":
            offs.append((q, op)); q += 1
    return [(o - qpos, b) for o, b in offs]


for sample, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print(f"===== {sample} =====")
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        n_mm2 = 0
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            rel = md_mismatch_pairs(md, int(qpos)) if md else []
            nonvar = [(d, b) for d, b in rel if d != 0]
            plus2 = [b for d, b in rel if d == 2]
            if base != "A" and plus2:
                n_mm2 += 1
            if base != "A" and nonvar:
                print(f"  {base}-read {aln.query_name} strand={'-' if aln.is_reverse else '+'} "
                      f"qlen={aln.query_length} qpos={qpos} mq={aln.mapping_quality} "
                      f"md={md} nonvar_mm(rel)={nonvar}")
        print("  reads w/ '+2 companion mismatch' among non-alt reads:", n_mm2)
    bam.close()