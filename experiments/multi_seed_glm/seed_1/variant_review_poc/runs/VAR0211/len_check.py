"""Quick length/clip context check: alt vs ref read lengths and clips."""
import sys
import statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor  # noqa: E402

CHROM, POS = "chr3", 131680246
zero = POS - 1
af = [r for r in open_tumor().fetch(CHROM, zero, POS + 1)
      if not r.is_unmapped and not r.is_secondary and not r.is_supplementary and not r.is_duplicate]

alt, ref = [], []
for r in af:
    if r.reference_start <= zero < r.reference_end:
        qpos = dict((rp, qp) for qp, rp in r.get_aligned_pairs(matches_only=False)).get(zero)
        if qpos is None:
            continue
        base = r.query_sequence[qpos].upper()
        bq = r.query_qualities[qpos]
        rec = (r.query_length, r.infer_query_length(), r.query_name[-14:], bq,
               (r.cigartuples or [])[:1], (r.cigartuples or [])[-1:])
        (alt if base == "T" else ref).append(rec)

print("ALT reads (qlen, aligned_len, name, bq, first_cigar, last_cigar):")
for x in alt:
    print("  ", x)
print("REF aligned_len distribution: median=%s mean=%.1f min=%s max=%s" % (
    st.median([x[1] for x in ref]), sum(x[1] for x in ref) / len(ref),
    min(x[1] for x in ref), max(x[1] for x in ref)))