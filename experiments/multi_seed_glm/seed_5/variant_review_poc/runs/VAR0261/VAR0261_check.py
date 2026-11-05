import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
chrom, pos = "chr6", 71782784  # 0-based
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    ref_nm, alt_nm = [], []
    for r in fh.fetch(chrom, pos, pos+1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if not r.is_proper_pair:
            continue
        if r.reference_start <= pos < r.reference_end:
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            seq = r.query_sequence
            off = pos - r.reference_start
            # query position accounting for indels via aligned pairs
            ap = r.get_aligned_pairs(matches_only=False)
            qpos = None
            for qp, rp in ap:
                if rp == pos and qp is not None:
                    qpos = qp
                    break
            if qpos is None:
                continue
            b = seq[qpos]
            q = r.query_qualities[qpos]
            if b == "C":
                ref_nm.append(nm)
            elif b == "G":
                alt_nm.append((nm, q))
    print(name, "ref_reads_n=%d ref_nm_median=%s" % (len(ref_nm), statistics.median(ref_nm) if ref_nm else None),
          "alt_reads_n=%d alt_nm=%s alt_bq=%s" % (len(alt_nm), sorted(a[0] for a in alt_nm), sorted(a[1] for a in alt_nm)))
