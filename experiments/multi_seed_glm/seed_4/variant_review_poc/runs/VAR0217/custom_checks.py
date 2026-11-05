import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

POS = 42710567  # 1-based
POSC0 = POS - 1

for name, opener in [("TUMOR", open_tumor), ("NORMAL", open_normal)]:
    fh = opener()
    ref_nms = []
    alt_nms = []
    ref_end_dist = []
    alt_reads = []
    bqs = []
    other = {}
    for r in fh.fetch("chr13", POSC0, POS):
        if r.is_unmapped or r.is_secondary or not r.is_proper_pair:
            pass  # still examine; tags below
        seq = r.query_sequence
        qual = r.query_qualities
        # find index of position POS in read
        pairs = r.get_aligned_pairs(matches_only=False)
        idx = None
        for qpos, rpos in pairs:
            if rpos == POSC0 and qpos is not None:
                idx = qpos
                break
        if idx is None:
            continue
        base = seq[idx]
        bq = qual[idx]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        end_dist = min(idx, len(seq) - 1 - idx)
        if base is None:
            continue
        # read's own start
        info = dict(base=base, bq=bq, nm=nm, end_dist=end_dist,
                    mapq=r.mapping_quality, strand="-" if r.is_reverse else "+",
                    start=r.reference_start, dup=r.is_duplicate, len=len(seq),
                    nm_tag=nm)
        if base in "ACGT":
            if base.upper() in ("A",):
                ref_nms.append(nm)
                ref_end_dist.append(end_dist)
            elif base.upper() == "G":
                alt_reads.append(info)
        else:
            other[base] = other.get(base, 0) + 1
    def med(xs):
        xs = sorted(x for x in xs if x is not None)
        if not xs: return None
        n = len(xs)
        return xs[n//2] if n % 2 else (xs[n//2-1]+xs[n//2])/2
    print(name)
    print("  ref reads n=%d  NM med=%s mean=%s  end_dist med=%s" % (
        len(ref_nms), med(ref_nms), sum(ref_nms)/max(len(ref_nms),1), med(ref_end_dist)))
    from collections import Counter
    print("  ref NM dist:", Counter(ref_nms))
    print("  other/indel bases at site:", other)
    for a in alt_reads:
        print("  ALT:", a)
    fh.close()