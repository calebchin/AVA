import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

def pileup(fh, chrom, pos0, pos1):
    counts = {}
    for p in range(pos0, pos1):
        counts[p] = collections.Counter()
    cycles_site, cycles_site1 = [], []
    for r in fh.fetch(chrom, pos0, pos1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        pairs = r.get_aligned_pairs()
        m = {}
        for qp, rp in pairs:
            if qp is not None and rp is not None:
                m[rp] = qp
        for p in counts:
            if p in m:
                counts[p][r.query_sequence[m[p]]] += 1
        if (pos0 + 1) in m:
            cycles_site.append(m[pos0 + 1])
        if (pos0 + 2) in m:
            cycles_site1.append(m[pos0 + 2])
    return counts, cycles_site, cycles_site1

POS = 22253328
for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    counts, cyc0, cyc1 = pileup(fh, "chr14", POS - 1, POS + 3)
    fh.close()
    for p in sorted(counts):
        if counts[p]:
            tot = sum(counts[p].values())
            print(f"[{name}] chr14:{p+1} depth={tot} {dict(counts[p])}")
    # cycle (offset from read start) = qp for the variant site and the +1 site
    print(f"[{name}] cycle(offset in read) at site: {collections.Counter(cyc0)}")
    print(f"[{name}] cycle(offset in read) at +1:  {collections.Counter(cyc1)}")