"""Pass 2: reconcile alt-read count, and compare alt reads vs ref reads at flanking
positions (consensus-based, not against a single letter)."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor  # noqa: E402

CHROM, POS, REF, ALT = "chr5", 31468784, "A", "G"
ZERO = POS - 1
FLANK = 5

h = open_tumor()
rows = []
for read in h.fetch(CHROM, ZERO - FLANK, ZERO + FLANK + 1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == ZERO or (ZERO - FLANK <= rp <= ZERO + FLANK):
            rows.append(dict(qname=read.query_name, rp=rp, base=read.query_sequence[qp].upper(),
                             bq=int(read.query_qualities[qp]), mapq=read.mapping_quality,
                             rev=read.is_reverse, dup=read.is_duplicate,
                             ins=abs(read.template_length)))
h.close()

# count alt reads with/without filters (extractor used some filter)
alt_rows = [r for r in rows if r["rp"] == ZERO and r["base"] == ALT]
print("total rows at center:", len([r for r in rows if r["rp"] == ZERO]))
print("alt rows raw:", list(collections.Counter(map(str, [(r["bq"], r["mapq"], r["dup"], "R" if r["rev"] else "F") for r in alt_rows])).elements()))
print("alt with bq>=20 and not dup:", sum(1 for r in alt_rows if r["bq"] >= 20 and not r["dup"]))

# consensus comparison: for each flank offset, base distribution among ref-supporting reads
center = [r for r in rows if r["rp"] == ZERO]
byq = collections.defaultdict(dict)
for r in rows:
    byq[r["qname"]][r["rp"]] = r

ref_reads = {q: d for q, d in byq.items() if d.get(ZERO, {}).get("base") == REF}
alt_reads = {q: d for q, d in byq.items() if d.get(ZERO, {}).get("base") == ALT}
print("n ref reads w/center:", len(ref_reads), " n alt reads w/center:", len(alt_reads))

mismatch_summary = []
for off in range(-FLANK, FLANK + 1):
    rp = ZERO + off
    if off == 0:
        continue
    refb = collections.Counter(d[rp]["base"] for q, d in ref_reads.items() if rp in d)
    if not refb:
        continue
    refcons = refb.most_common(1)[0][0]
    n_alt = sum(1 for q, d in alt_reads.items() if rp in d)
    n_dis = sum(1 for q, d in alt_reads.items() if rp in d and d[rp]["base"] != refcons)
    n_refdis = sum(1 for q, d in ref_reads.items() if rp in d and d[rp]["base"] != refcons)
    mismatch_summary.append(dict(offset=off, ref_consensus=refcons,
                                 n_alt_with_pos=n_alt, n_alt_disagree=n_dis,
                                 n_ref_disagree=n_refdis))
print("flank agreement (alt vs ref-consensus):")
for m in mismatch_summary:
    print(m)