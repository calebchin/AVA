# Where do mismatches fall on the alt reads? NM includes the variant base itself;
# check whether remaining mismatches cluster (misalignment signature) or are spread.
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor
import pysam  # noqa

CHROM, POS1, REF, ALT = "chr6", 155025114, "C", "T"
POS0 = POS1 - 1

for col in open_tumor().pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                               max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None or not aln.query_sequence:
            continue
        base = aln.query_sequence[qpos].upper()
        if base != ALT:
            continue
        # walk aligned pairs, list mismatch positions (query offset)
        mism = []
        for q, r, basec in aln.get_aligned_pairs(with_seq=True):
            if q is None or r is None or basec is None:
                continue
            rb = basec.upper()
            qb = aln.query_sequence[q].upper()
            if qb != rb and qb not in "N" and rb != "N":
                mism.append((q - qpos, r - POS0))
        print(dict(mapq=aln.mapping_quality, readlen=aln.query_length,
                   qpos_of_alt=qpos, mismatches_rel_alt=sorted(mism)))