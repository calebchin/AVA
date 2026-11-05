import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import collections

CHROM = "chr19"
# check both positions of the twin haplotype
for pos1 in (11556735, 11556736):
    print(f"--- pos {pos1}")
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        pos0 = pos1 - 1
        counts = collections.Counter()
        cs = collections.Counter()   # C-supporting read qnames and BQs
        for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                q = pr.query_position
                if q is None or a.query_sequence is None:
                    continue
                b = a.query_sequence[q].upper()
                bq = int(a.query_qualities[q])
                counts[b] += 1
                if b != "T":
                    cs[(a.query_name, b, bq, int(a.mapping_quality), a.is_read2)] += 1
        print(f"  {tag}: counts={dict(counts)}  non-T support: {sorted(cs)}")
        bam.close()