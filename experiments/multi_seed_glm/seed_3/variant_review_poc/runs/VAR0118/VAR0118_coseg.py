import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

def fetch(fh, pos0):
    rows = []
    for read in fh.fetch("chr7", pos0 - 60, pos0 + 60):
        if read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        rows.append(read)
    return rows

LOCUS0, NB0, S1_0 = 77064412, 77064405, 77064343  # 0-based: our locus, neighbor T>C, G>C site

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    reads = fetch(fh, LOCUS0)
    n_rev_withA = n_rev_withoutA = 0
    nbC_withA = nbC_withoutA = 0
    # also count reads carrying neighbor C with quality info
    for read in reads:
        q = None
        for qq, rr in read.get_aligned_pairs(matches_only=False):
            if rr == LOCUS0 and qq is not None:
                q = qq; break
        if q is None:
            continue
        base = read.query_sequence[q]
        # neighbor base
        nb = None
        for qq, rr in read.get_aligned_pairs(matches_only=False):
            if rr == NB0 and qq is not None:
                nb = (read.query_sequence[qq], read.query_qualities[qq]); break
        s1 = None
        for qq, rr in read.get_aligned_pairs(matches_only=False):
            if rr == S1_0 and qq is not None:
                s1 = (read.query_sequence[qq], read.query_qualities[qq]); break
        hasA = base == "A"
        hasC_nb = (nb is not None and nb[0] == "C")
        hasC_s1 = (s1 is not None and s1[0] == "C")
        if read.is_reverse:
            if hasA:
                n_rev_withA += 1
                nbC_withA += hasC_nb
            else:
                n_rev_withoutA += 1
                nbC_withoutA += hasC_nb
        # track s1 among alt reads
        if hasA:
            print(f"{name} altRead rev={read.is_reverse} start={read.reference_start} mq={read.mapping_quality} nb={'C' if hasC_nb else (nb[0] if nb else '-')} nbq={nb[1] if nb else '-'} s1={'C' if hasC_s1 else (s1[0] if s1 else '-')} s1q={s1[1] if s1 else '-'}")
        else:
            pass
    print(f"== {name}: tumorRevWithA alt={n_rev_withA}; revWithoutA={n_rev_withoutA}")
    print(f"   neighbor-C among alt reads: {nbC_withA}/{n_rev_withA}; neighbor-C among ref reverse reads: {nbC_withoutA}/{n_rev_withoutA}")
    # neighbor C overall among reverse reads
    nbC_rev = sum(1 for read in reads if read.is_reverse and any(
        rr == NB0 and read.query_sequence[qq] == "C" for qq, rr in read.get_aligned_pairs(matches_only=False) if qq is not None))
    revtot = sum(1 for read in reads if read.is_reverse and any(rr == LOCUS0 for _, rr in read.get_aligned_pairs(matches_only=False) if _ is not None))
    print(f"   neighbor-C total on reverse reads: {nbC_rev}")