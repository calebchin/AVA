"""Debug v2: count reads covering the site, forward vs reverse, base calls."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POSL = 158420231
def run(open_fn, nm):
    reads = list(open_fn().fetch("chr5", POSL - 60, POSL + 60))
    print(nm, "n_reads", len(reads))
    n_fwd = n_rev = n_cover_fwd = n_cover_rev = 0
    pos_zero = []
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or r.is_qcfail:
            continue
        if r.is_reverse:
            n_rev += 1
        else:
            n_fwd += 1
        pairs = dict(r.get_aligned_pairs(matches_only=True))
        q = pairs.get(POSL)
        if q is None:
            continue
        if r.is_reverse:
            n_cover_rev += 1
        else:
            n_cover_fwd += 1
            b = r.query_sequence[q]
            pos_zero.append((r.query_alignment_start, b, r.flag))
    print(nm, "prim_fwd", n_fwd, "prim_rev", n_rev, "cover_fwd", n_cover_fwd, "cover_rev", n_cover_rev)
    for s, b, f in sorted(pos_zero)[:15]:
        print("  fwd: alnstart=%d base=%s flag=%d  dist5=%d" % (s, b, f, POSL - s))
    revb = []
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or r.is_qcfail or not r.is_reverse:
            continue
        pairs = dict(r.get_aligned_pairs(matches_only=True))
        q = pairs.get(POSL)
        if q is not None:
            revb.append(r.query_sequence[q])
    from collections import Counter
    print(nm, "rev base counts:", Counter(revb))
    fwdc = Counter(b for _, b, _ in pos_zero)
    print(nm, "fwd base counts:", fwdc)

run(bam_access.open_tumor, "TUMOR")
run(bam_access.open_normal, "NORMAL")