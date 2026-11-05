import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam, bam_access
CHROM, POS0 = "chr5", 77993444 - 1
for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    for off in (0, 1, 2):
        c = Counter(); bq = []
        for col in bam.pileup(CHROM, POS0+off, POS0+off+1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
                qp = pr.query_position
                if qp is not None and aln.query_sequence is not None:
                    c[aln.query_sequence[qp].upper()] += 1
                    if aln.query_qualities is not None:
                        bq.append(int(aln.query_qualities[qp]))
        print(f"{tag} pos {CHROM}:{POS0+off+1} bases={dict(c)} bq med={sorted(bq)[len(bq)//2] if bq else None} min={min(bq) if bq else None}")
    bam.close()
