"""ADDENDUM 2: single-pass window pileup (fixes finished-iterator bug) + ref-read end-dist."""
import sys, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 54919551, "C", "T"
W = 5
POS0 = POS1 - 1

cols = collections.defaultdict(list)
for name, opener in (("TUMOR ", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    cols = collections.defaultdict(list)
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        cols[col.reference_pos] = list(col.pileups)
    print(f"== {name} window {POS1-W}-{POS1+W} ==")
    for p0 in range(POS0 - W, POS0 + W + 1):
        counts = collections.Counter(); nm_hist = collections.Counter()
        for pr in cols[p0]:
            aln, qpos = pr.alignment, pr.query_position
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if qpos is None:
                counts["*delskip*"] += 1; continue
            counts[aln.query_sequence[qpos].upper()] += 1
        print(f"  {CHROM}:{p0+1}  {dict(counts)}")
    bam.close()
