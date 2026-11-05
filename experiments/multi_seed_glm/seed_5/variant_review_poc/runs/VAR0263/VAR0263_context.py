"""VAR0263 follow-up 2: strand-stratified BQ at locus + end-distance distribution,
to test whether forward reads are even capable of showing a high-quality call here."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr14", 90695175
p0 = POS - 1

def base_and_bq(read, pos0):
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            return read.query_sequence[qpos], read.query_qualities[qpos]
        if rpos > pos0:
            return None, None
    return None, None

tf = open_tumor()
stats = {"fwd": [], "rev": []}
for r in tf.fetch(CHROM, p0, POS):
    b, q = base_and_bq(r, p0)
    if b is None:
        continue
    # distance from variant base to nearest read alignment end
    d_end = min(p0 - r.reference_start, r.reference_end - 1 - p0)
    key = "rev" if r.is_reverse else "fwd"
    stats[key].append((b, q, d_end, r.mapping_quality))

for key, rows in stats.items():
    qs = [q for _, q, _, _ in rows]
    ds = [d for _, _, d, _ in rows]
    print(key, "n=", len(rows), "bases=", dict(collections.Counter(b for b, _, _, _ in rows)))
    print("  BQ: min/med/max =", min(qs), sorted(qs)[len(qs)//2], max(qs))
    print("  end_dist sorted:", sorted(ds))
    print("  frac end_dist<=30:", sum(1 for d in ds if d <= 30) / len(ds))
    print("  MQ<30 count:", sum(1 for *_, m in rows if m < 30))

nf = open_normal()
nstats = {"fwd": [], "rev": []}
for r in nf.fetch(CHROM, p0, POS):
    b, q = base_and_bq(r, p0)
    if b is None:
        continue
    key = "rev" if r.is_reverse else "fwd"
    nstats[key].append((b, q))
for key, rows in nstats.items():
    print("normal", key, "n=", len(rows), "bases=", dict(collections.Counter(b for b, _ in rows)),
          "BQmin/med =", min(q for _, q in rows) if rows else None,
          sorted(q for _, q in rows)[len(rows)//2] if rows else None)