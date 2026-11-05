import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos1 = "chr19", 42482665
pos0 = pos1 - 1
for label, bam in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("==", label)
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            base = a.query_sequence[q].upper() if q is not None and a.query_sequence else None
            bq = a.query_qualities[q] if q is not None and a.query_qualities is not None else None
            if base != "T":
                continue
            print(f"  name={a.query_name} start={a.reference_start} end={a.reference_end} "
                  f"strand={'-' if a.is_reverse else '+'} baseT bq={bq} mapq={a.mapping_quality} "
                  f"dup={a.is_duplicate} flag={a.flag} mate_ref={a.next_reference_id} "
                  f"mate_pos={a.next_reference_start} proper={a.is_proper_pair} "
                  f"read1={a.is_read1} read2={a.is_read2} len={a.query_length} cigar={a.cigarstring}")
