import sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
chrom, pos0 = "chr9", 85626697

def parse(cig):
    return [(int(n), c) for n, c in re.findall(r'(\d+)([MIDNSHP=X])', cig)]

def tab(bam, label):
    rows = collections.Counter()
    for pr in bam.pileup(chrom, pos0, pos0+1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pr.reference_pos != pos0: continue
        for pu in pr.pileups:
            a = pu.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_duplicate or pu.is_del: continue
            base = pu.alignment.query_sequence[pu.query_position]
            cig = parse(a.cigarstring)
            p = a.reference_start
            ds = []
            for n, c in cig:
                if c == "D": ds.append((p, n))
                if c in "MDN=D": p += n
            dstr = ";".join("%d:%d" % d for d in ds) if ds else "none"
            rows[(base, dstr)] += 1
    print(label)
    for k, v in rows.most_common(10):
        print("   base=%s del(refpos:len)=%s n=%d" % (k[0], k[1], v))

tab(open_tumor(), "TUMOR")
tab(open_normal(), "NORMAL")
