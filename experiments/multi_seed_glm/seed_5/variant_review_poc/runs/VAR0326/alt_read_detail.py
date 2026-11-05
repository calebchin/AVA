"""Detail on the single alt read for VAR0326: where are its 2 mismatches, and
is there any read-neighbor (same tile/x,y cluster) sharing the mismatch signature?
Also: fragment-level uniqueness and local error-rate baseline at this locus."""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, P0 = "chr7", 115563235

out = {}
bam = open_tumor()
# consensus per position over 117bp window read by the alt read
alt_read = None
cons = {}
cover = collections.Counter()
for r in bam.fetch(CHROM, P0 - 116, P0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.mapping_quality < 20:
        continue
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if P0 - 120 <= rp <= P0 + 120:
            b = r.query_sequence[qp]
            cons.setdefault(rp, collections.Counter())[b]
            cover[rp] += 1
            if r.reference_start == 115563168 and r.query_sequence[qp] == "T" and rp == P0:
                alt_read = r

mm = []
if alt_read is not None:
    seq = alt_read.query_sequence
    for qp, rp in alt_read.get_aligned_pairs(matches_only=True):
        b = seq[qp]
        if rp in cons and cons[rp]:
            top = cons[rp].most_common(1)[0][0]
            if b != top:
                tot = sum(cons[rp].values())
                bq = alt_read.query_qualities[qp]
                mm.append({"pos1": rp + 1, "read_qpos": qp, "read_base": b,
                           "consensus": top, "consensus_count": cons[rp][top],
                           "total": tot, "bq": int(bq),
                           "dist_from_variant": rp - P0})
out["alt_read_mismatches_vs_consensus"] = mm
out["alt_read_name"] = alt_read.query_name if alt_read else None

# same-fragment check: any other read with identical start + similar coords (dup stack)
starts = collections.Counter()
for r in bam.fetch(CHROM, P0 - 116, P0 + 1):
    starts[(r.reference_start, r.next_reference_start if r.next_reference_id >= 0 else None)] += 1
out["alt_fragment_start_count"] = starts.get((115563168, 115563438), None)
out["top_fragment_starts_near"] = starts.most_common(5)

# locus error baseline: count of all non-C bases seen at locus across all MQ>=20 primary reads (tumor)
alts_at_locus = collections.Counter()
for r in bam.fetch(CHROM, P0, P0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    qp = P0 - r.reference_start
    if 0 <= qp < len(r.query_sequence):
        alts_at_locus[r.query_sequence[qp]] += 1
out["tumor_locus_all_bases_counts"] = dict(alts_at_locus)

nrm = open_normal()
n_alts = collections.Counter()
for r in nrm.fetch(CHROM, P0, P0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    qp = P0 - r.reference_start
    if 0 <= qp < len(r.query_sequence):
        n_alts[r.query_sequence[qp]] += 1
out["normal_locus_all_bases_counts"] = dict(n_alts)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0326/alt_read_detail.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))