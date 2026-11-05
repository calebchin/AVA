import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 73231719  # 0-based

for bam, label in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    print("==", label, "==")
    base_counts = {}
    ref_nm = []
    for r in bam.fetch(CHROM, POS-60, POS+61):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        try:
            ref_nm.append(r.get_tag("NM"))
        except KeyError:
            pass
        if not r.query_sequence:
            continue
        for qpos, rpos in r.get_aligned_pairs():
            if rpos is None or qpos is None:
                continue
            if POS-60 <= rpos <= POS+60:
                b = r.query_sequence[qpos]
                bq = r.query_qualities[qpos] if r.query_qualities is not None else 0
                base_counts.setdefault(rpos, {}).setdefault((b, bq >= 20), 0)
                base_counts[rpos][(b, bq >= 20)] += 1
    print("positions with non-majority bases in +/-60 window:")
    for rpos in sorted(base_counts):
        d = base_counts[rpos]
        tot = sum(d.values())
        maj = max(d, key=lambda k: d[k])
        others = {f"{k[0]}|bq>=20:{k[1]}": v for k, v in d.items() if k != maj and v > 0}
        if others and tot >= 5:
            print(f"  pos {rpos+1} tot={tot} maj={maj[0]} nonmaj={others}")
    from collections import Counter
    print("NM dist:", dict(sorted(Counter(ref_nm).items())), "n=", len(ref_nm))
    bam.close()
