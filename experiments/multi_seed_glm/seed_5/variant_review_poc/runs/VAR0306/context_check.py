import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr15", 29835374  # 0-based
W = 120

def profile(handle, label):
    mism = collections.Counter()   # per-offset (abs) mismatch counts
    depth = collections.Counter()
    base = collections.defaultdict(collections.Counter)
    nreads = 0
    nm_all = []
    for r in handle.fetch(CHROM, POS - W, POS + W + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        nreads += 1
        nm_all.append(r.get_tag("NM") if r.has_tag("NM") else None)
        seq = r.query_sequence
        qual = r.query_qualities
        for rp, qpos in r.get_aligned_pairs(matches_only=True):
            if POS - W <= rp <= POS + W:
                depth[rp] += 1
                base[rp][seq[qpos]] += 1
    print(f"== {label}: {nreads} primary reads in window; NM median-ish={sorted(nm_all)[:3]}..")
    # Report positions with notable non-ref majority or heterogeneity, excluding the candidate
    for rp in sorted(depth):
        if rp == POS:
            continue
        c = base[rp]
        tot = sum(c.values())
        top, topn = c.most_common(1)[0]
        nonmaj = tot - topn
        if nonmaj >= 3:
            off = rp - POS
            print(f"  pos {rp} (off {off:+d}): depth={tot} bases={dict(c)} nonmajor={nonmaj} ({nonmaj/tot:.2f})")
    return nreads

def around(handle, label):
    for r in handle.fetch(CHROM, POS - 40, POS + 41):
        pass

with open_tumor() as t, open_normal() as n:
    pt = profile(t, "TUMOR")
    pn = profile(n, "NORMAL")

# Base at candidate in normal and tumor at exact pos
def exact(handle, label):
    c = collections.Counter()
    for r in handle.fetch(CHROM, POS, POS + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        for rp, qpos in r.get_aligned_pairs(matches_only=True):
            if rp == POS:
                c[r.query_sequence[qpos]] += 1
    print(f"{label} exact pos {POS+1}: {dict(c)}")

with open_tumor() as t, open_normal() as n:
    exact(t, "TUMOR")
    exact(n, "NORMAL")
