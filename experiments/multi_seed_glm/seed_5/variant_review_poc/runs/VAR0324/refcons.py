import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor

chrom, pos0, W = "chr9", 85626697, 140
bam = open_tumor()
cols = {}
alts, refs = [], []
locus_reads = {}
for pr in bam.pileup(chrom, pos0-W, pos0+W+1, truncate=False, stepper="nofilter", min_base_quality=0):
    p = pr.reference_pos
    if p == pos0:
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_refskip or pu.is_del: continue
            (alts if pu.alignment.query_sequence[pu.query_position]=="C" else refs).append(pu.alignment)
    if not (pos0-W <= p <= pos0+W): continue
    c = collections.Counter()
    for pu in pr.pileups:
        a = pu.alignment
        if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate: continue
        if pu.is_refskip or pu.is_del: continue
        c[pu.alignment.query_sequence[pu.query_position]] += 1
    cols[p] = c

# consensus from ALL reads except the single locus C mismatch is fine; ref reads only to mimic reference haplotype
refcons = {}
for p, c in cols.items():
    tot = sum(c.values())
    if tot >= 10:
        refcons[p] = c.most_common(1)[0][0]

shared = collections.Counter(); per_read = []
for a in alts:
    m = [(p-pos0, q.lower()) for p,q in a.get_aligned_pairs(matches_only=True) if p in refcons and q.upper()!=refcons[p]]
    per_read.append(a.get_tag("NM"))
    for x in m: shared[x[0]] += 1
print("alt reads:", len(alts), "NM dist:", collections.Counter(per_read))
print("mismatch positions vs consensus (offset -> #alt reads differing):", sorted(shared.items(), key=lambda x:-x[1])[:15])
print("total alt-read mismatch events:", sum(shared.values()), "avg per read:", sum(shared.values())/max(1,len(alts)))
# how many positions have >=10 alt reads differing
for off, n in sorted(shared.items(), key=lambda x:-x[1])[:8]:
    p = pos0+off
    print("offset %d: col=%s n_differ=%d" % (off, dict(cols[p]), n))
