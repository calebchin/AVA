"""VAR0250 round 6: full-read mismatch maps for the 4 alt reads (whole aligned span),
plus normal-sample check at those same positions, plus normal alt scan at locus."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22192342, "A", "C"
p0 = POS - 1
L, R = p0 - 250, p0 + 250

tn = open_tumor()
tumor_reads = [r for r in tn.fetch(CHROM, L, R)
               if not (r.is_secondary or r.is_supplementary or r.is_unmapped)]

cols = collections.defaultdict(list)
for rd in tumor_reads:
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        cols[refpos].append((rd.query_sequence[qpos], rd.query_qualities[qpos], rd.mapping_quality))
cons = {}
for refpos in sorted(cols):
    counts = collections.Counter()
    for b, q, mq in cols[refpos]:
        counts[b] += 2.0 if mq >= 40 else 1.0
    b = counts.most_common(1)[0][0]
    cons[refpos] = b

ALT_NAMES = {"K00139:315:HKKFGBBXX:5:2128:11109:21165",
             "K00139:315:HKKFGBBXX:7:1208:30394:23415",
             "K00139:315:HKKFGBBXX:5:2223:16072:35211",
             "K00139:315:HKKFGBBXX:3:1122:16489:29498"}

out = []
for rd in tumor_reads:
    if rd.query_name not in ALT_NAMES:
        continue
    mism = []
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        if refpos in cons and rd.query_sequence[qpos] != cons[refpos]:
            mism.append({"pos1": refpos + 1, "con": cons[refpos],
                         "read": rd.query_sequence[qpos], "bq": rd.query_qualities[qpos]})
    out.append({"qname": rd.query_name[-12:], "start1": rd.reference_start + 1,
                "end1": rd.reference_end, "mapq": rd.mapping_quality,
                "cigar": rd.cigarstring, "nm": rd.get_tag("NM"), "mismatches": mism})
print(json.dumps(out, indent=1))

# how rare is the alt base at each of those mismatch positions in tumor + normal?
nn = open_normal()
ncols = collections.defaultdict(list)
for rd in nn.fetch(CHROM, L, R):
    if rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
        continue
    for qpos, refpos in rd.get_aligned_pairs(matches_only=True):
        ncols[refpos].append(rd.query_sequence[qpos])

interesting = set()
for block in out:
    for m in block["mismatches"]:
        interesting.add(m["pos1"] - 1)
pos_summary = {}
for rp in sorted(interesting):
    tc = collections.Counter(b for b, q, mq in cols.get(rp, []))
    ncc = collections.Counter(ncols.get(rp, []))
    pos_summary[rp + 1] = {"tumor": dict(tc), "normal": dict(ncc),
                           "consensus": cons.get(rp)}
print(json.dumps(pos_summary, indent=1))

# scan whole +/-60 for columns where the alt base C appears in the NORMAL at all
c_in_normal = {rp + 1: sum(1 for b in ncols[rp] if b == "C") for rp in range(p0 - 30, p0 + 31) if rp in ncols}
print(json.dumps({"normal_C_counts_pm30": c_in_normal}, indent=1))