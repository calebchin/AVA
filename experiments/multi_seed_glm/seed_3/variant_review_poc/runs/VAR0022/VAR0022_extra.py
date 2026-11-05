import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr11", 115457796, "G", "A"

def frac_near_end(f):
    tot = near5 = near30 = 0
    dists = []
    lens = []
    for r in f.fetch(CHROM, POS - 1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None or r.query_qualities is None:
            continue
        # find read offset at POS
        rp = None
        for qp, refp in r.get_aligned_pairs(matches_only=True):
            if refp == POS - 1:
                rp = qp
                break
        if rp is None:
            continue
        ln = r.query_length
        # distance to nearest read end
        d = min(rp, ln - 1 - rp)
        tot += 1
        if d <= 4: near5 += 1
        if d <= 29: near30 += 1
        dists.append(d)
        lens.append(ln)
        base = seq[rp]
        bq = r.query_qualities[rp]
        if base == ALT:
            print(f"ALTREAD strand={'-' if r.is_reverse else '+'} bq={bq} mapq={r.mapping_quality} d={d} len={ln} start={r.reference_start} nm={r.get_tag('NM') if r.has_tag('NM') else None}")
    return tot, near5, near30, sorted(dists), sorted(set(lens))

with open_tumor() as ft:
    print("TUMOR alt reads:")
    ft_altd = []
    t_tot, t_n5, t_n30, _, _ = frac_near_end(ft)
    print(f"TUMOR primary-with-base: {t_tot} near5={t_n5} near30={t_n30}")

with open_normal() as fn:
    print("NORMAL:")
    n_tot, n_n5, n_n30, _, _ = frac_near_end(fn)
    print(f"NORMAL primary-with-base: {n_tot} near5={n_n5} near30={n_n30}")
    # background distribution summary for tumor done above