import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 10018523  # 1-based
REF, ALT = "T", "C"

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    sam = opener()
    counts = collections.Counter()  # (strand, base, enddist_bin, bq_bin) -> n
    for r in sam.fetch("chr3", POS - 1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None or qual is None:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp == POS - 1 and qp is not None:
                base = seq[qp]
                bq = int(qual[qp])
                if r.is_reverse:
                    enddist = (r.reference_end if r.reference_end else POS) - POS
                    # distance from 3' end of alignment on reference; use query-space
                    enddist = (len(seq) - 1 - qp)
                else:
                    enddist = qp
                bins = (r.is_reverse and "-" or "+", base, "<=10bp_end" if enddist <= 10 else ">10bp_end", bq < 25)
                counts[bins] += 1
    print(name, "total primary reads seen:", sum(counts.values()))
    for k in sorted(counts):
        print("   strand=%s base=%s end_dist=%s lowBQ=%s : %d" % (k[0], k[1], k[2], k[3], counts[k]))
    sam.close()