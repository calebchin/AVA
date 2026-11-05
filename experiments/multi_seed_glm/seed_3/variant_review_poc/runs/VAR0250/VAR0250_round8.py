"""VAR0250 round 8: per-column low-frequency non-consensus base scan +/-30 in tumor,
with strand of the non-consensus bases, mirroring the locus signature."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS = "chr14", 22192342
p0 = POS - 1
L, R = p0 - 40, p0 + 41

fh = open_tumor()
rows = []
for rd in fh.fetch(CHROM, L, R):
    if rd.is_secondary or rd.is_supplementary or rd.is_unmapped or rd.is_duplicate:
        continue
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        if L <= refpos < R:
            rows.append((refpos, rd.query_sequence[qpos], rd.query_qualities[qpos],
                         '-' if rd.is_reverse else '+', rd.mapping_quality))

cols = collections.defaultdict(list)
for rp, b, q, s, mq in rows:
    cols[rp].append((b, q, s, mq))

report = {}
for rp in sorted(cols):
    tot = len(cols[rp])
    bcount = collections.Counter(b for b, q, s, mq in cols[rp])
    main, n_main = bcount.most_common(1)[0]
    non = [(b, q, s, mq) for b, q, s, mq in cols[rp] if b != main]
    # non-consensus but BQ>=30 (hard-error style, excludes low-BQ noise)
    hard = [(b, s, mq) for b, q, s, mq in non if q >= 30]
    if tot >= 20 and non:
        report[rp + 1] = {"main": main, "n": tot,
                          "noncons_total": len(non),
                          "noncons_BQge30": len(hard),
                          "noncons_strand": collections.Counter(s for b, q, s, mq in non),
                          "noncons_detail": [(b, q, s) for b, q, s, mq in sorted(non, key=lambda x: -x[1])][:6]}
print(json.dumps(report, indent=1))