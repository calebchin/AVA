import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
chrom = "chr9"
site0, delpos = 32260558-1, 32260539

# how many deletions anchored near 32260538-540, split by allele at site
def probe(h, name):
    print("="*60, name)
    idx = collections.Counter()
    for r in h.fetch(chrom, delpos-3, delpos+5):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        ap = r.get_aligned_pairs()
        alle = next(("alt" if (q is not None and r.query_sequence[q]=='C') else "ref" if (q is not None and r.query_sequence[q]=='A') else "na"
                     for q, rp in ap if rp == site0), None)
        for q, rp in ap:
            if q is None and rp is not None and abs(rp-delpos) <= 3:
                idx[(alle, rp, ("D" if any(op==2 for op,_ in r.cigartuples) else "?"))] += 0  # placeholder
        # count D ops with anchor pos
        cpos = r.reference_start
        for op, ln in r.cigartuples:
            if op == 2:
                if abs(cpos - delpos) <= 6:
                    idx[(alle, cpos)] += 1
            elif op not in (1, 2, 4):
                cpos += ln
        # insertions too
        cpos = r.reference_start
        for op, ln in r.cigartuples:
            if op == 1:
                if abs(cpos-delpos) <= 6:
                    idx[(alle, "I@%d" % cpos)] += 1
            elif op not in (1, 2, 4):
                cpos += ln
    return idx

it = probe(open_tumor(), "TUMOR")
inn = probe(open_normal(), "NORMAL")
print("TUMOR indels near 32260539 by (allele@site, pos):", dict(it))
print("NORMAL indels near 32260539 by (allele@site, pos):", dict(inn))

# also: consensus base at 32260539 in tumor ref reads, from spanning window
print()
for name, h in (("T", open_tumor()), ("N", open_normal())):
    bases = collections.Counter()
    for r in h.fetch(chrom, delpos, delpos+1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        ap = r.get_aligned_pairs(matches_only=True)
        q = next((qq for qq, rp in ap if rp == delpos), None)
        if q is not None: bases[r.query_sequence[q]] += 1
    print(name, "bases at 32260539:", dict(bases))
