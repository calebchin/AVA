import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr15"
POS0 = 29835374

def pairs_of(r):
    out = []
    for a, b in r.get_aligned_pairs():
        if a is None or b is None: continue
        # detect order: the ~1e8 value is ref
        if a > 10_000_000: ref, q = a, b
        else: ref, q = b, a
        out.append((ref, q))
    return out

def prof(handle, label):
    base = collections.defaultdict(collections.Counter)
    nm = collections.Counter()
    nreads = 0
    for r in handle.fetch(CHROM, POS0-200, POS0+200):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        nreads += 1
        if r.has_tag("NM"): nm[r.get_tag("NM")] += 1
        seq = r.query_sequence
        for ref, q in pairs_of(r):
            if POS0-200 <= ref <= POS0+200:
                base[ref][seq[q]] += 1
    print(f"== {label}: {nreads} reads, NM={dict(sorted(nm.items()))}")
    for rp in sorted(base):
        c = base[rp]; tot = sum(c.values())
        nonmaj = tot - c.most_common(1)[0][1]
        if nonmaj >= 3 and rp != POS0:
            print(f"  pos {rp+1} (off {rp-POS0:+d}): depth={tot} {dict(c)} nonmaj={nonmaj} ({nonmaj/tot:.0%})")
    for rp in range(POS0-3, POS0+4):
        c = base[rp]
        print(f"  [near] pos {rp+1}: depth={sum(c.values())} {dict(c)}")

with open_tumor() as t, open_normal() as n:
    prof(t, "TUMOR"); prof(n, "NORMAL")
