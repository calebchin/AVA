"""VAR0250 round 3: fixed pair order (query_pos, ref_pos) with matches_only=True.
(1) consensus context from ref reads, (2) full mismatch maps of alt reads,
(3) mate support for alt fragments, (4) alt-read base BQ at locus."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22192342, "A", "C"
p0 = POS - 1
left, right = p0 - 60, p0 + 61

res = {"per_col_unusual": [], "alt_read_detail": []}

consensus = None
cmap = {}

# ---- 1. consensus from TUMOR ref reads ----
fh = open_tumor()
cols = collections.defaultdict(list)
for rd in fh.fetch(CHROM, left, right):
    if rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
        continue
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        cols[refpos].append((rd.query_sequence[qpos], rd.query_qualities[qpos], rd.mapping_quality))
cons_bases = []
for refpos in sorted(cols):
    counts = collections.Counter()
    for b, q, mq in cols[refpos]:
        counts[b] += (2.0 if mq >= 40 else 1.0) * (1.0 if q >= 20 else 0.2)
    tot = sum(counts.values())
    b, c = counts.most_common(1)[0]
    f = c / tot
    cons_bases.append(b)
    if refpos != p0 and f < 0.95:
        res["per_col_unusual"].append(
            {"pos_1based": refpos + 1, "top": b, "frac": round(f, 2),
             "n": tot, "counts": dict(counts)})
consensus = "".join(cons_bases)
cmap = {refpos: i for i, refpos in enumerate(sorted(cols))}
res["context_span_1based"] = [left + 1, max(cols) + 1 if cols else None]
res["context_121bp_center_marked"] = (
    consensus[cmap[p0] - 10:cmap[p0]] + "[" + consensus[cmap[p0]] + "]" +
    consensus[cmap[p0] + 1:cmap[p0] + 11] if p0 in cmap else None)
print(json.dumps({"context": res["context_121bp_center_marked"],
                  "unusual_cols": res["per_col_unusual"]}, indent=1))

# ---- 2. alt reads: mismatch maps + mates ----
fh2 = open_tumor()
for rd in fh2.fetch(CHROM, p0, p0 + 1):
    if rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
        continue
    qs0, qp0 = None, None
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        if refpos == p0:
            qs0, qp0 = qpos, refpos
    if qs0 is None:
        continue
    base_here = rd.query_sequence[qs0]
    tag = "ALT" if base_here == ALT else ("REF" if base_here == REF else "OTHER")
    if tag != "ALT":
        continue
    mism = []
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        if p0 - 40 <= refpos <= p0 + 40 and refpos in cmap:
            cb = consensus[cmap[refpos]]
            rb = rd.query_sequence[qpos]
            if cb and rb != cb:
                mism.append({"pos_1based": refpos + 1, "con": cb, "read": rb,
                             "bq": rd.query_qualities[qpos]})
    dist_left = qs0
    dist_right = rd.query_length - 1 - qs0
    detail = {"read": rd.query_name, "flag_flags": {
                  "paired": rd.is_paired, "proper": rd.is_proper_pair,
                  "dup": rd.is_duplicate, "rev": rd.is_reverse, "r2": rd.is_read2},
              "mapq": rd.mapping_quality, "base": base_here, "bq": rd.query_qualities[qs0],
              "nm": rd.get_tag("NM") if rd.has_tag("NM") else None,
              "start_1based": rd.reference_start + 1, "end_1based": rd.reference_end,
              "read_len": rd.query_length, "dist_to_start": dist_left, "dist_to_end": dist_right,
              "mismatches_pm40": mism}
    # mate support
    if rd.is_paired and rd.next_reference_start >= 0:
        mA = -1; mB = -1
        for m in fh2.fetch(CHROM, rd.next_reference_start, max(rd.next_reference_start + 1, min(right, rd.reference_end))):
            if m.query_name == rd.query_name and m.is_read2 != rd.is_read2 and not m.is_secondary and not m.is_supplementary:
                if m.reference_start <= p0 < m.reference_end:
                    mq = dict((refpos, qpos) for qpos, refpos in m.get_aligned_pairs(matches_only=True))
                    if p0 in mq:
                        detail["mate_base_at_locus"] = m.query_sequence[mq[p0]]
                        detail["mate_bq"] = m.query_qualities[mq[p0]]
                        detail["mate_mapq"] = m.mapping_quality
                        detail["mate_start_1based"] = m.reference_start + 1
                        break
    res["alt_read_detail"].append(detail)

print(json.dumps(res["alt_read_detail"], indent=1))