#!/usr/bin/env python
"""Inspect local mismatch context (positions, bases, BQ) for alt vs a few ref reads."""
import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 85701891, "G", "T"
POS0 = POS1 - 1

bt = bam_access.open_tumor()
alt_details = []
ref_mm_summary = []
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq_al = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        # walk aligned pairs within +/-25bp for mismatch map
        mms = []
        try:
            for p in aln.get_aligned_pairs(with_seq=True):
                if p[0] is None or p[1] is None or p[2] is None:
                    continue
                if p[2] in "Nn":
                    continue
                rb = p[2].upper(); qb = aln.query_sequence[p[0]].upper()
                if rb != qb and abs(p[1] - POS0) <= 25:
                    bq = int(aln.query_qualities[p[0]]) if aln.query_qualities is not None else None
                    mms.append(dict(pos=p[1] + 1, ref=rb, read=qb, bq=bq,
                                    is_locus=(p[0] == qpos)))
        except Exception as e:
            mms = [{"err": str(e)}]
        rec = dict(qname=aln.query_name, rev=bool(aln.is_reverse),
                   r1=bool(aln.is_read1), r2=bool(aln.is_read2),
                   start=int(aln.reference_start), mapq=int(aln.mapping_quality),
                   base=base, bq=bq_al, mm25=mms)
        if base == ALT:
            alt_details.append(rec)
        else:
            ref_mm_summary.append((base, len(mms)))
bt.close()

print("ALT reads (mismatches within +/-25bp of locus):")
for a in alt_details:
    print(json.dumps(a))
ref_mm_counts = sorted(c for _, c in ref_mm_summary)
print("REF reads: bases=" + "".join(sorted(set(b for b, _ in ref_mm_summary))) +
      " mismatch-counts-within-25bp=" + str(ref_mm_counts))