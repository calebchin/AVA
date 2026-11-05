import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos0 = "chr9", 85626697
def check(bam, label):
    alt_cig, ref_cig = collections.Counter(), collections.Counter()
    alt_nm, ref_nm = collections.Counter(), collections.Counter()
    alt_I, ref_I = [], []
    for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pr.reference_pos != pos0: continue
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_refskip or pu.is_del: continue
            cig = collections.Counter()
            for (n, op) in a.cigartuples or []:
                if op in (1,2,3,4): cig[op] += n
            nm = a.get_tag("NM") if a.has_tag("NM") else None
            if pu.alignment.query_sequence[pu.query_position]=="C":
                alt_cig[sum(cig.values())] += 1; alt_nm[nm] += 1
                alt_I.append((cig.get(1,0), cig.get(2,0), cig.get(3,0), cig.get(4,0)))
            else:
                ref_cig[sum(cig.values())] += 1; ref_nm[nm] += 1
                ref_I.append((cig.get(1,0), cig.get(2,0), cig.get(3,0), cig.get(4,0)))
    print(label, "ALT reads n=", sum(alt_cig.values()), "nonM cigar ops per read:", dict(alt_cig), "NM:", dict(alt_nm))
    print(label, "REF reads n=", sum(ref_cig.values()), "nonM cigar ops per read:", dict(ref_cig), "NM:", dict(ref_nm))
    if ref_cig and ref_nm:
        tot_n = sum(ref_cig.values())
        print(label, "ref indel examples:", ref_I[:5])
    print(label, "alt indelsamples:", alt_I[:5])

check(open_tumor(), "TUMOR")
check(open_normal(), "NORMAL")
