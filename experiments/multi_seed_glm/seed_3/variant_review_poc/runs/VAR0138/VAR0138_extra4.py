import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr14"
# 1-based positions -> 0-based rp
rp_var = 22253328 - 1       # C>A candidate
rp_next = 22253329 - 1     # adjacent position
rp_next2 = 22253330 - 1

def report(name, fh):
    # collect at the two positions, keyed by read (to link haplotypes)
    reads = collections.defaultdict(dict)
    for r in fh.fetch(CHROM, rp_next2 - 5, rp_next2 + 5):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or not r.query_sequence:
            continue
        pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs() if rp is not None and qp is not None)
        for rp in (rp_var, rp_next, rp_next2):
            if rp in pairs:
                reads[(name, r.query_name, r.reference_start)][rp] = (r.query_sequence[pairs[rp]], r.query_qualities[pairs[rp]], r.is_reverse, r.mapping_quality)
    var = collections.Counter(v[rp_var][0] for v in reads.values() if rp_var in v)
    nxt = collections.Counter(v[rp_next][0] for v in reads.values() if rp_next in v)
    n2 = collections.Counter(v[rp_next2][0] for v in reads.values() if rp_next2 in v)
    print(f"== {name} ==")
    print(f"  counts @ {rp_var+1}(var): {dict(var)}")
    print(f"  counts @ {rp_next+1}   : {dict(nxt)}")
    print(f"  counts @ {rp_next2+1}  : {dict(n2)}")
    # haplotype linking
    link = collections.Counter((v.get(rp_var, ('-','-',0,0))[0], v.get(rp_next, ('-','-',0,0))[0]) for v in reads.values())
    print(f"  haplotypes (var,next): {dict(link)}")
    # G at next: strand + mean var-position BQ
    g_reads = [(k, v) for k, v in reads.items() if v.get(rp_next, (0,))[0] == 'G']
    if g_reads:
        strands = collections.Counter('R' if v[rp_next][2] else 'F' for _, v in g_reads)
        bqs_var = [v[rp_var][1] for _, v in g_reads if rp_var in v]
        starts = sorted({k[2] for k, _ in g_reads})
        print(f"  G@{rp_next+1}: n={len(g_reads)} strands={dict(strands)} distinct_starts={len(starts)} min_start={starts[0]} max_start={starts[-1]} varBQ(med)={sorted(bqs_var)[len(bqs_var)//2] if bqs_var else None}")

report("TUMOR", open_tumor())
report("NORMAL", open_normal())