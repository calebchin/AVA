"""Scratch check VAR0070: raw base histogram at chr12:78194764 (all reads incl. non-primary),
plus +/- window context base histogram to confirm reference base and coordinate correctness."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0, REF, ALT = "chr12", 78194764 - 1, "C", "T"

def sample(bam, label):
    hist = collections.Counter()
    nbq = collections.Counter()
    extra = collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            tag = ("dup" if aln.is_duplicate else
                   "sec" if aln.is_secondary else
                   "supp" if aln.is_supplementary else "prim")
            if qpos is not None and aln.query_sequence is not None:
                b = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
            else:
                b, bq = "DEL/SKIP", -1
            hist[(tag, b)] += 1
            if b == ALT:
                nbq[bq // 10 * 10] += 1
            extra[(tag, b)] += 0
    print(label, "depth-hist:", dict(hist))
    print(label, "alt-BQ-bucket:", dict(nbq))

sample(open_tumor(), "TUMOR")
sample(open_normal(), "NORMAL")