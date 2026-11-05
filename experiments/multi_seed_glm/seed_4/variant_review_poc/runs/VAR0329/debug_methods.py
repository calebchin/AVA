"""Debug: compare bam.pileup(truncate=True) bases vs raw fetch bases,
per read, at chr3:116128879, in one run."""
import sys
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr3", 116128879
pos0 = POS - 1

for tag, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    # method 1: pileup, exactly like shared extractor
    c1 = Counter(); n1 = 0
    seen_names1 = {}
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            print(f"[{tag}] pileup iterator stopped at ref_pos {col.reference_pos}, expected {pos0}")
            break
        for pr in col.pileups:
            n1 += 1
            aln = pr.alignment
            if pr.query_position is not None and aln.query_sequence is not None:
                b = aln.query_sequence[pr.query_position].upper()
                c1[b] += 1
                seen_names1[aln.query_name] = (b, aln.is_reverse, pr.query_position,
                                               aln.reference_start)
    # method 2: raw fetch
    c2 = Counter(); n2 = 0
    seen_names2 = {}
    for aln in bam.fetch(CHROM, pos0, POS):
        if aln.is_unmapped:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp == pos0:
                b = aln.query_sequence[qp].upper()
                c2[b] += 1
                n2 += 1
                seen_names2[aln.query_name] = (b, aln.is_reverse, qp, aln.reference_start)
                break
    print(f"[{tag}] pileup: n={n1} {dict(c1)}")
    print(f"[{tag}] fetch : n={n2} {dict(c2)}")
    # disagreements on same read name
    common = set(seen_names1) & set(seen_names2)
    dis = [(nm, seen_names1[nm], seen_names2[nm]) for nm in common
           if seen_names1[nm][0] != seen_names2[nm][0] or seen_names1[nm][1] != seen_names2[nm][1]]
    print(f"[{tag}] common reads: {len(common)}, disagreement rows: {len(dis)}")
    for d in dis[:5]:
        print(f"[{tag}]   {d}")
    bam.close()