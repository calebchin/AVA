import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr11"
POS0 = 1690548  # our site, 0-based
CTX = [1690541 - 1, 1690542 - 1, 1690543 - 1, 1690548 - 1, 1690549 - 1, 1690550 - 1, 1690551 - 1]

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    h = opener()
    print(f"=== {name} : bases at context positions in reads covering the site ===")
    for r in h.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs(matches_only=True))
        seq = r.query_sequence
        qual = r.query_qualities
        bases = []
        for p in CTX:
            qp = pairs.get(p)
            if qp is None:
                bases.append("-")
            else:
                bases.append(f"{seq[qp]}({qual[qp]})")
        is_alt = seq[pairs.get(POS0, 0)] == "G" and pairs.get(POS0) is not None
        tag = "ALT" if is_alt else "ref"
        print(f"  {tag:3s} {r.query_name[:30]} start={r.reference_start+1} len={r.cigarstring} mq={r.mapping_quality} "
              f"1090542..10551: {' '.join(bases)}")
    h.close()