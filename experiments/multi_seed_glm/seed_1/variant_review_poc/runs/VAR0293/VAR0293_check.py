import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr19", 32282318

def scan(fh):
    obs = collections.defaultdict(list)  # readname -> [(pos, base)] mismatches near locus
    for p in fh.pileup(CHROM, POS-1-60, POS-1+60, stepper="all",
                       min_base_quality=0, min_mapping_quality=0):
        if p.reference_pos == POS-1 or abs(p.reference_pos - (POS-1)) > 60:
            continue
        for r in p.pileups:
            if not r.is_del and not r.is_refskip and r.alignment.query_sequence:
                b = r.alignment.query_sequence[r.query_position]
                if b in "ACGT":
                    obs[r.alignment.query_name].append((p.reference_pos, b))
    return obs

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    obs = scan(fh)
    # per-position base composition -> infer local consensus to spot systematic artifacts
    bypos = collections.defaultdict(collections.Counter)
    for qn, lst in obs.items():
        for pos, b in lst:
            bypos[pos][b] += 1
    minority = {}
    for pos, c in sorted(bypos.items()):
        tot = sum(c.values())
        top, n = c.most_common(1)[0]
        for b, k in c.items():
            if b != top and tot >= 20 and k <= 3:
                minority[pos] = (b, k, tot, n)
    print(name, "positions with minority (<=3 of >=20) non-majority calls in +/-60bp:", len(minority))
    for pos, v in sorted(minority.items()):
        print("  pos", pos, "minority base", v[0], "count", v[1], "of", v[2], "(majority", v[3], ")")
    fh.close()
