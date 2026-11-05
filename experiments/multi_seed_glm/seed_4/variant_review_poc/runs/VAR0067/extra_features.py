import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

POS = 18276465  # 0-based for chr20:18276466

for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    reads = list(bam.fetch("chr20", POS, POS + 1))
    print(f"== {label} ==")
    nms_ref, nms_all = [], []
    alts = []
    homopoly = []
    for r in reads:
        if r.mapping_quality == 0 or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # find base at POS
        idx = r.get_reference_positions().index(POS) if POS in r.get_reference_positions() else None
        if idx is None:
            continue
        base = seq[idx]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        nms_all.append(nm)
        if base == "C":  # alt
            alts.append(dict(read=r.query_name, strand="-" if r.is_reverse else "+",
                             nm=nm, bq=qual[idx], mapq=r.mapping_quality,
                             start=r.reference_start+1, end=r.reference_end, length=len(seq),
                             idx0=idx, len_read=len(seq), pair=r.is_read1,
                             mate_pos=r.next_reference_start+1 if r.next_reference_start >= 0 else None,
                             dup=r.is_duplicate))
        else:
            nms_ref.append(nm)
    print("alt reads:")
    for a in alts:
        print(" ", a, "end_dist_left=%d end_dist_right=%d" % (a["idx0"], a["len_read"] - 1 - a["idx0"]))
    print("ref NM distribution:", sorted(nms_ref)[:5], "... max:", max(nms_ref) if nms_ref else None,
          " mean:", statistics.mean(nms_ref) if nms_ref else None)
    print("n alt:", len(alts), "n ref with pos:", len(nms_ref))

    # window context: count non-ref bases in 21bp window to spot local damage / context-specific errors
    from collections import Counter
    c = Counter()
    for r in reads:
        if r.mapping_quality == 0 or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        rp = r.get_reference_positions()
        seq = r.query_sequence
        q = r.query_qualities
        for i, p in enumerate(rp):
            if POS - 15 <= p <= POS + 15 and q[i] >= 30 and seq[i] not in ("G") :
                c.setdefault(p, []).append((seq[i], "-" if r.is_reverse else "+"))
    for p in sorted(c):
        if p != POS:
            print(" window", p+1, c[p])
    bam.close()