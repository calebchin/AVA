import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
chrom, pos0 = "chr9", 85626697

def tab(bam, label):
    crosstab = collections.Counter()
    dpos = collections.Counter()
    for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pr.reference_pos != pos0: continue
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_refskip or pu.is_del: continue
            base = pu.alignment.query_sequence[pu.query_position]
            # find D ops in ref coords
            ds = []
            p = a.reference_start
            for n, op in a.cigartuples or []:
                if op == 2: ds.append((p, n))
                if op in (0,2,3): p += n
            dflag = tuple(ds)
            crosstab[(base, dflag)] += 1
            for d in ds: dpos[d] += 1
    print(label)
    for k, v in crosstab.most_common():
        print("   base=%s deletions=%s n=%d" % (k[0], k[1], v))
    print("   D positions:", dpos.most_common(6))

tab(open_tumor(), "TUMOR")
tab(open_normal(), "NORMAL")
