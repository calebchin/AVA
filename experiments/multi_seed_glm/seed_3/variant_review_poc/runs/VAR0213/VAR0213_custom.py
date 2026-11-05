import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr14", 31824554  # 1-based
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    win = 20
    bam = opener()
    counts = {p: collections.Counter() for p in range(POS - win, POS + win + 1)}
    fwd_counts = {p: collections.Counter() for p in range(POS - win, POS + win + 1)}
    nreads = 0
    for r in bam.fetch(CHROM, POS - 1 - win, POS + win):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        nreads += 1
        for rr, base in zip(r.get_reference_positions(), r.query_sequence):
            if rr + 1 in counts:
                counts[rr + 1][base] += 1
                if not r.is_reverse:
                    fwd_counts[rr + 1][base] += 1
    print(f"== {name} window=+/-{win} reads={nreads}")
    for p in sorted(counts):
        c = counts[p]
        tot = sum(c.values())
        if not tot:
            continue
        refbase, rc = c.most_common(1)[0]
        err = tot - rc
        cf = fwd_counts[p]
        totf = sum(cf.values())
        errT_fwd = cf.get("T", 0)
        fwdTfrac = errT_fwd / totf if totf else 0.0
        if p == POS or err >= 3 or fwdTfrac > 0.02:
            print(f"  pos {p}: ref={refbase} n={tot} {dict((b, c[b]) for b in 'ACGT' if c[b])} "
                  f"err={err} fwd_n={totf} fwd_T={errT_fwd} fwd_Tfrac={errT_fwd/totf if totf else 0:.3f}"
                  f"{' <-- candidate' if p == POS else ''}")
    bam.close()