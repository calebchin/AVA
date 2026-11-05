import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal
P0 = 183067823  # 0-based for 1-based 183067824
for name, op in (("tumor", open_tumor), ("normal", open_normal)):
    bam = op()
    rows = []
    for r in bam.fetch("chr1", P0 - 60, P0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        pairs = dict((rp, (r.query_sequence[q], r.query_qualities[q]))
                     for q, rp in r.get_aligned_pairs(matches_only=True))
        if P0 in pairs:
            b, q = pairs[P0]
        else:
            b, q = None, None
        n23 = pairs.get(P0 - 1); n25 = pairs.get(P0 + 1)
        rows.append((b, q, r, n23, n25))
    alt = [x for x in rows if x[0] == "T"]
    ref = [x for x in rows if x[0] == "G"]
    print(name, "reads at 824:", len(rows), "T:", len(alt), "G:", len(ref),
          "no-align:", len(rows) - len(alt) - len(ref))
    for b, q, r, n23, n25 in alt:
        print(f"  {r.query_name} strand {'-' if r.is_reverse else '+'} mq {r.mapping_quality} "
              f"dq {r.is_duplicate} start1 {r.reference_start + 1} cigar {r.cigarstring} "
              f"bq@824 {q} base@823 {n23} base@825 {n25}")
    # how many ref reads have a low-BQ T-mismatch-like signature: count reads where 823 is T
    t823 = [ (b823,q823) for b,q,r,(b823,q823),(n25) in rows if b == "G" and b823 == "T"]
    print("  ref-reads with T at 823:", len(t823), t823[:8])
    bam.close()
