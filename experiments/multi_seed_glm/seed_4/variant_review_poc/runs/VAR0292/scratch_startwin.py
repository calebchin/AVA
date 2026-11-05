import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

L1 = 105771431  # candidate, 0-based
L2 = 105771478  # co-mismatch, 0-based

def gather(bam, tag):
    # every primary read whose alignment reference span intersects the locus
    per_read = {}
    for read in bam.fetch("chr14", L1, L1 + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
            continue
        if read.query_sequence is None or read.query_qualities is None:
            continue
        base1 = bq1 = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == L1:
                base1 = read.query_sequence[qp].upper()
                bq1 = read.query_qualities[qp]
        base2 = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == L2:
                base2 = read.query_sequence[qp].upper()
        if base1 is None:
            continue
        per_read[(read.query_name, read.reference_start, read.is_reverse)] = dict(
            base1=base1, bq1=bq1, base2=base2, mapq=read.mapping_quality,
            qlen=len(read.query_sequence), nm=int(read.get_tag("NM")) if read.has_tag("NM") else None,
            start=read.reference_start, rev=read.is_reverse)

    tab = Counter()
    for v in per_read.values():
        tab[(v["start"], v["base1"], v["base2"], v["rev"], v["mapq"])] += 1
    keys = sorted(tab, key=lambda k: (k[0], str(k[1]), str(k[2]), k[3], k[4]))
    print(f"== {tag}: reads covering candidate 105771432: {len(per_read)}")
    print("   start  b1(bq) b2 rev  mq  n")
    for k in keys:
        v = {"start": k[0], "b1": k[1], "b2": k[2], "rev": k[3], "mq": k[4]}
        print(f"   {v['start']}  {v['b1']} {v['b2']}  rev={v['rev']}  mq={v['mq']}  n={tab[k]}")
    # summary
    tot = len(per_read)
    alt = sum(1 for v in per_read.values() if v["base1"] == "C")
    print(f"   summary: covering 432: {tot}, C@432 (alt): {alt}, "
          f"T(ref): {tot - alt}")

bt = bam_access.open_tumor()
gather(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
gather(bn, "NORMAL")
bn.close()