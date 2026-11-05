import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr15"
with open_tumor() as t:
    print("tumor refs:", t.references[:8])
    print("tumor lengths:", t.lengths[:8])
    reads = list(t.fetch(CHROM, 29835374, 29835375))
    print("fetch exact count:", len(reads))
    for r in reads[:5]:
        print(" read", r.query_name, "ref_start", r.reference_start, "ref_end", r.reference_end,
              "cigar", r.cigarstring[:40])
        aps = r.get_aligned_pairs()
        print("  n_pairs", len(aps), "first", aps[:2])
        pos_cover = [rp for rp,q in aps if rp == 29835374]
        print("  covers 29835374?", pos_cover)
    wreads = list(t.fetch(CHROM, 29835174, 29835575))
    print("fetch window count:", len(wreads))
    if wreads:
        r = wreads[0]
        print("window first read:", r.query_name, r.reference_start, r.reference_end, r.cigarstring[:30])
        aps = r.get_aligned_pairs()
        inwin = [rp for rp,q in aps if rp is not None and 29835174 <= rp <= 29835574]
        print("in-window pairs:", len(inwin), inwin[:5], inwin[-5:] if inwin else "")
