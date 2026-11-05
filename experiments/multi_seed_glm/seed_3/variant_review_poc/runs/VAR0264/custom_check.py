import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

pos = 53949  # 1-based
chrom = "chr12"

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    it = f.fetch(chrom, pos - 1, pos)
    nm = collections.Counter()
    alt_by_mate = collections.Counter()
    alt_bases = collections.Counter()
    baseq_by_base = collections.defaultdict(list)
    for r in it:
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None:
            continue
        # find offset of pos within read
        refpos = r.reference_start
        # use get_index to check base at pos
        off = pos - 1 - refpos
        tags = dict(r.get_tags()) if r.get_tags() else {}
        n = tags.get("NM")
        # count via aligned pairs if NM tag absent
        if off < 0 or off >= len(seq):
            continue
        # ensure pos not within deletion: check via aligned blocks roughly
        b = seq[off]
        nm[(b, n)] += 1
        if b == "A":
            alt_by_mate[r.is_read1] += 1
            baseq_by_base["A"].append(qual[off])
        baseq_by_base[b].append(qual[off])
    print(name, "base counts (base, NMtag):")
    for k, v in sorted(nm.items(), key=lambda x: -x[1])[:12]:
        print("   ", k, v)
    print("  alt A mate split:", dict(alt_by_mate))
    q = baseq_by_base["A"]
    if q:
        print("  A baseq min/mean:", min(q), sum(q) / len(q))
    f.close()