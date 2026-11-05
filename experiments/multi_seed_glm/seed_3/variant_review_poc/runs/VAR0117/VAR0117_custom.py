import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

POS = 96869818 - 1  # 0-based
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    print("="*20, name)
    reads = list(fh.fetch("chr12", POS, POS + 1))
    print("reads fetched:", len(reads))
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # find offset of the locus base within the query
        off = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS:
                off = qp
                break
        base = seq[off] if off is not None else "?"
        bqual = qual[off] if off is not None else -1
        tag = "ALT" if base == "G" else ("REF" if base.upper() in ("C",) else "other")
        if tag == "ALT" or abs((r.query_length or 0) - (off or 0)) < 60:
            pass
        print(f"{tag:5} flag={r.flag} strand={'+' if not r.is_reverse else '-'} "
              f"pos_in_read={off} readlen={r.query_length} bq={bqual} mq={r.mapping_quality} "
              f"NM={dict(r.get_tags()) and next((v for t,v in r.get_tags() if t=='NM'), None)} "
              f"start={r.reference_start} end={r.reference_end} clip={r.cigarstring[:25]}")
    fh.close()