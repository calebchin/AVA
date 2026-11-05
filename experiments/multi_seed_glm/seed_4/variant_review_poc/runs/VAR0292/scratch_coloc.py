import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

L1 = 105771431  # 0-based for chr14:105771432 (candidate)
L2 = 105771478  # 0-based for chr14:105771479 (co-mismatch site)

def gather(bam, tag):
    per_read = {}
    for read in bam.fetch("chr14", L2, L2 + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
            continue
        if read.query_sequence is None or read.query_qualities is None:
            continue
        base2 = bq2 = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == L2:
                base2 = read.query_sequence[qp].upper()
                bq2 = read.query_qualities[qp]
        if base2 is None:
            continue
        base1 = bq1 = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == L1:
                base1 = read.query_sequence[qp].upper()
                bq1 = read.query_qualities[qp]
        key = (read.query_name, read.reference_start)
        per_read[key] = dict(base2=base2, bq2=bq2, base1=base1, mapq=read.mapping_quality,
                             rev=read.is_reverse, nm=int(read.get_tag("NM")) if read.has_tag("NM") else None,
                             qlen=len(read.query_sequence), start=read.reference_start)
    tab = Counter()
    for v in per_read.values():
        if v["base1"] is None:
            tab[("no432cov", v["base2"])] += 1
        else:
            tab[(v["base1"], v["base2"])] += 1
    print(f"== {tag}: reads covering 105771479: {len(per_read)}")
    for k, c in sorted(tab.items()):
        print(f"   base@432={k[0] if k[0]!='no432cov' else 'nocov'} base@479={k[1]}  n={c}")
    # detail for reads whose 479 base is not the modal
    modal, _ = Counter(v["base2"] for v in per_read.values()).most_common(1)[0]
    odd = [(v["start"], v["base1"], v["base2"], v["bq2"], v["bq2"], v["mapq"], v["qlen"], v["nm"], v["rev"])
           for v in per_read.values() if v["base2"] != modal]
    print(f"   modal base@479 = {modal}; non-modal reads: {len(odd)}")
    for o in odd[:20]:
        print("    ", dict(start=o[0], b1=o[1], b2=o[2], bq2=o[3], mq=o[5], qlen=o[6], nm=o[7], rev=o[8]))
    return

bt = bam_access.open_tumor()
gather(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
gather(bn, "NORMAL")
bn.close()