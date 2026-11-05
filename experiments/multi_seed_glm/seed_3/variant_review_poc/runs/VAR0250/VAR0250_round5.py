"""VAR0250 round 5: single wide fetch, cache reads, then all analyses offline.
(1) consensus from ref reads, (2) per-alt-read mismatch maps + mate bases,
(3) ref-read NM baseline, (4) strand/pos detail."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22192342, "A", "C"
p0 = POS - 1
L, R = p0 - 200, p0 + 200

fh = open_tumor()
tumor_reads = [r for r in fh.fetch(CHROM, L, R)
               if not (r.is_secondary or r.is_supplementary or r.is_unmapped)]
print(json.dumps({"fetched_tumor_reads": len(tumor_reads),
                  "covering_locus": sum(1 for r in tumor_reads if r.reference_start <= p0 < r.reference_end)}))

cols = collections.defaultdict(list)
for rd in tumor_reads:
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        cols[refpos].append((rd.query_sequence[qpos], rd.query_qualities[qpos], rd.mapping_quality))
cons_bases, unusual = [], []
for refpos in sorted(cols):
    counts = collections.Counter()
    for b, q, mq in cols[refpos]:
        counts[b] += (2.0 if mq >= 40 else 1.0) * (1.0 if q >= 20 else 0.2)
    tot = sum(counts.values())
    b, c = counts.most_common(1)[0]
    if c / tot < 0.95 and refpos != p0:
        unusual.append({"pos1": refpos + 1, "top": b, "frac": round(c / tot, 3), "n": tot})
    cons_bases.append(b)
consensus = "".join(cons_bases)
idx = {refpos: i for i, refpos in enumerate(sorted(cols))}
print(json.dumps({"unusual_cols_121bp": [u for u in unusual if abs(u["pos1"] - POS) <= 60]}, indent=1))

# alt reads + mates (mate found by name among fetched reads)
by_name = collections.defaultdict(list)
for rd in tumor_reads:
    by_name[(rd.query_name, rd.is_read2)].append(rd)

alt_details, ref_nm = [], []
for rd in tumor_reads:
    if not (rd.reference_start <= p0 < rd.reference_end):
        continue
    hit = [q for q, rpos in rd.get_aligned_pairs(matches_only=True) if rpos == p0]
    if not hit:
        continue
    q = hit[0]
    b = rd.query_sequence[q]
    if b == REF:
        ref_nm.append(rd.get_tag("NM") if rd.has_tag("NM") else None)
        continue
    if b != ALT:
        print(json.dumps({"OTHER_read": {"qname": rd.query_name, "base": b}}), "\n")
        continue
    mism = []
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        if abs(refpos - p0) <= 40 and refpos in idx:
            cb = consensus[idx[refpos]]
            rb = rd.query_sequence[qpos]
            if cb and rb != cb:
                mism.append({"pos1": refpos + 1, "con": cb, "read": rb,
                             "bq": rd.query_qualities[qpos]})
    d = {"qname": rd.query_name, "mapq": rd.mapping_quality,
         "bq_here": rd.query_qualities[q], "qpos": q, "len": rd.query_length,
         "dist_start": q, "dist_end": rd.query_length - 1 - q,
         "nm": rd.get_tag("NM") if rd.has_tag("NM") else None,
         "start1": rd.reference_start + 1, "end1": rd.reference_end,
         "strand": "-" if rd.is_reverse else "+", "is_read2": rd.is_read2,
         "mismatches_pm40": mism}
    mate = None
    for cand in by_name[(rd.query_name, not rd.is_read2)]:
        if cand.reference_start <= p0 < cand.reference_end:
            mh = [qq for qq, rp in cand.get_aligned_pairs(matches_only=True) if rp == p0]
            if mh:
                mate = {"mate_base": cand.query_sequence[mh[0]],
                        "mate_bq": cand.query_qualities[mh[0]],
                        "mate_mapq": cand.mapping_quality,
                        "mate_start1": cand.reference_start + 1}
    d["mate_at_locus"] = mate
    alt_details.append(d)

print(json.dumps(alt_details, indent=1))
import statistics
print(json.dumps({"ref_nm_median": statistics.median([x for x in ref_nm if x is not None]),
                  "ref_nm_mean": round(statistics.mean([x for x in ref_nm if x is not None]), 2)}))