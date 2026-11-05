import sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
chrom, pos0 = "chr9", 85626697

def tab(bam, label):
    combos = collections.Counter()
    dgen = collections.Counter()
    for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pr.reference_pos != pos0: continue
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_del: continue
            base = pu.alignment.query_sequence[pu.query_position]
            cig = a.cigarstring
            sig = re.sub(r'(?:\d+M)+', 'M', re.sub(r'(\d+M)(\d+M)', r'\1\2', cig))
            # simpler: keep ops letters only
            ops = "".join(c for c in re.sub(r'\d+', ' ', cig).split())
            combos[(base, ops, a.get_tag("NM") if a.has_tag("NM") else None)] += 1
            # map D ops to ref coords
            p = a.reference_start; alen = 0
            cigl = a.cigartuples
            for n, op in cigl:
                if op == 2: dgen[(p)] += 1
                if op in (0,2,3): p += n
    print(label)
    for k, v in combos.most_common(12):
        print("   base=%s cigarops=%s NM=%s n=%d" % k, ) if False else print("   base=%s cigarops=%s NM=%s n=%d" % (k[0], k[1], k[2], v))
    print("   deletion ref positions:", dgen.most_common(8))

tab(open_tumor(), "TUMOR")
tab(open_normal(), "NORMAL")
