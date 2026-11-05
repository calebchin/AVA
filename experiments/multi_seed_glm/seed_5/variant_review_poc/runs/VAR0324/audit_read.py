import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
chrom, pos0, W = "chr9", 85626697, 160
bam = open_tumor()
cols = {}
for pr in bam.pileup(chrom, pos0-W, pos0+W+1, truncate=False, stepper="nofilter", min_base_quality=0):
    p = pr.reference_pos
    if not (pos0-W <= p <= pos0+W): continue
    c = collections.Counter()
    for pu in pr.pileups:
        a = pu.alignment
        if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate: continue
        if pu.is_refskip or pu.is_del: continue
        c[pu.alignment.query_sequence[pu.query_position]] += 1
    cols[p] = c.most_common(1)[0][0]

done = 0
for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
    if pr.reference_pos != pos0: continue
    for pu in pr.pileups:
        a = pu.alignment
        if pu.alignment.query_sequence[pu.query_position] != "C": continue
        if done >= 4: break
        done += 1
        mm = [(p, pu2.alignment.query_sequence[pu2.query_position] if False else q, cols.get(p)) for p,q in a.get_aligned_pairs(matches_only=True) if cols.get(p) and q.upper()!=cols[p].upper()]
        print(a.query_name[:16], "cigar", a.cigarstring, "NM", a.get_tag("NM") if a.has_tag("NM") else None, "rlen", a.infer_read_length())
        print("   mismatches vs consensus:", mm)
    if done >= 4: break
