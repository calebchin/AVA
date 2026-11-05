import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr15", 29835374  # 0-based
W = 150

def prof(handle, label):
    base = collections.defaultdict(collections.Counter)
    nm = collections.Counter()
    nreads = 0
    for r in handle.fetch(CHROM, POS - W, POS + W + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        nreads += 1
        if r.has_tag("NM"): nm[r.get_tag("NM")] += 1
        seq = r.query_sequence
        for rp, qpos in r.get_aligned_pairs():
            if qpos is None or rp is None:
                continue
            if POS - W <= rp <= POS + W:
                base[rp][seq[qpos]] += 1
    print(f"== {label}: {nreads} primary reads; NM dist={dict(sorted(nm.items()))}")
    for rp in sorted(base):
        c = base[rp]
        tot = sum(c.values())
        nonmaj = tot - c.most_common(1)[0][1]
        if nonmaj >= 3:
            print(f"  pos {rp} (off {rp-POS:+d}, 1b {rp+1}): depth={tot} bases={dict(c)} nonmaj={nonmaj} ({nonmaj/tot:.0%})")

def exact(handle, label):
    c = collections.Counter()
    n = 0
    for r in handle.fetch(CHROM, POS, POS + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        for rp, qpos in r.get_aligned_pairs():
            if rp == POS and qpos is not None:
                n += 1
                c[r.query_sequence[qpos]] += 1
    print(f"{label} chr15:{POS+1}: n={n} {dict(c)}")

with open_tumor() as t, open_normal() as n:
    prof(t, "TUMOR"); prof(n, "NORMAL")
    exact(t, "TUMOR"); exact(n, "NORMAL")
