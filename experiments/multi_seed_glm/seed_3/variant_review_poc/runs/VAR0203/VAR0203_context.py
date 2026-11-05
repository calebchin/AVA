import sys, json
from collections import Counter

wd = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc"
sys.path.insert(0, wd + "/scripts")
sys.path.insert(0, wd)
from bam_access import open_tumor, open_normal

CHROM, POS = "chr11", 127384987
W = 60  # window each side

def window_profile(bam, label):
    counts = {}  # pos -> {base: count}
    strand_counts = {}  # pos -> {'+':[ref,alt...], '-':[...]}  using read strand, alt==non-ref
    refbase = None
    start, end = POS - W, POS + W
    for r in bam.fetch(CHROM, start - 1, end):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if not seq:
            continue
        quals = r.query_qualities
        for qpos, rpos0, refb in r.get_aligned_pairs(with_seq=True):
            if rpos0 is None or qpos is None:
                continue
            if not (start <= rpos0 < end):
                continue
            b = seq[qpos].upper()
            q = quals[qpos] if quals is not None else -1
            p1 = rpos0 + 1
            counts.setdefault(p1, Counter())[b] += 1
            strand_counts.setdefault(p1, {'+': Counter(), '-': Counter()})['+' if not r.is_reverse else '-'][b] += 1
            if p1 == POS:
                refbase = refb
    # summarize mismatch (non-consensus >1 at any position) and per-position G>T/C>A error spectrum
    nonconsensus = []
    for p1 in sorted(counts):
        c = counts[p1]
        tot = sum(c.values())
        if tot == 0:
            continue
        top = c.most_common(1)[0][0]
        for b, n in c.items():
            if b != top and n >= 1:
                nonconsensus.append((p1, top, b, n, tot, round(n / tot, 3)))
    return refbase, nonconsensus

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    refb, mm = window_profile(bam, name)
    print(f"== {name} window chr11:{POS-W}-{POS+W} ref@site={refb}")
    print(f"positions with any non-consensus base: {len(mm)}")
    at_site = [m for m in mm if m[0] == POS]
    print("AT SITE:", at_site)
    # count by (top->b) spectrum
    spec = Counter((m[1], m[2], m[4]) for m in mm)
    print("mismatch spectrum (consensus, other, depth) -> count:")
    for k, v in sorted(spec.items()):
        print("  ", k, v)
    print("positions covered but with >=1 non-ref supporting read (detail, max 40):")
    for m in mm[:40]:
        print("  pos", m[0], "cons", m[1], m[2], f"{m[3]}/{m[4]}", f"vaf~{m[5]}")
    bam.close()