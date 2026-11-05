import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr6", 155025114  # 1-based
idx = POS - 1

def pileup_stats(bam):
    nms_ref, nms_alt = [], []
    starts, alts = collections.Counter(), []
    mism_types = collections.Counter()
    with bam:
        for r in bam.fetch(CHROM, max(0, idx - 100), POS + 100):
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            seq = r.query_sequence
            qua = r.query_qualities
            q = None
            for rp, qp in r.get_aligned_pairs():
                if rp == idx:
                    if qp is None:
                        break
                    q = qp
                    break
            if q is None:
                continue  # deleted / skipped at site
            base = seq[q]
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            if base == "T":
                alts.append((r.flag, qua[q], r.mapping_quality, nm,
                             r.query_name, q - r.reference_start,
                             r.reference_start, r.query_length))
                mism_types["alt_NM"] += 0
            nms_ref.append(nm)
            starts[(r.reference_start, r.is_reverse, r.next_reference_start or 0)] += 1
    return nms_ref, alts, starts

for name, bam in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    nms_ref, alts, starts = pileup_stats(bam)
    nms_ref = [n for n in nms_ref if n is not None]
    print(f"== {name} ==")
    if nms_ref:
        print(f"ref-read NM: median={statistics.median(nms_ref)} mean={statistics.mean(nms_ref):.2f} "
              f"p90={sorted(nms_ref)[int(0.9*len(nms_ref))-1]} max={max(nms_ref)} n={len(nms_ref)}")
    print(f"distinct (start,strand,mate) tuples among all reads: {len(starts)}; top dup tuple: {starts.most_common(3)}")
    for a in alts:
        print("  ALT read:", {"flag": a[0], "bq": a[1], "mq": a[2], "nm": a[3],
                                "dist_from_left_end": a[5], "start": a[6], "len": a[7]})
