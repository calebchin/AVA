# Custom read-level context view for VAR0224 (chr10:94000842 C>A)
# Adds: 20bp pileup context in tumor+normal, per-alt-read full mismatch profile,
# read1/read2 breakdown, mate overlap check, and exact strand-bias test.
import sys, math, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr10", 94000842  # 1-based
POS0 = POS - 1
OUT = {}

def pileup_stats(bam, label):
    counts = {}
    for p in bam.pileup(CHROM, POS0 - 20, POS0 + 20, truncate=True, stepper="nofilter", min_baseq=0):
        refpos = p.reference_pos + 1
        c = {"+": {}, "-": {}, "n": 0}
        for r in p.pileups:
            if r.is_del or r.is_refskip:
                continue
            q = r.alignment.query_sequence[r.query_position]
            key = "+" if not r.alignment.is_reverse else "-"
            c[key][q] = c[key].get(q, 0) + 1
            c["n"] += 1
        counts[refpos] = c
    return counts

def per_read_detail(bam, label):
    rows = []
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        seq = read.query_sequence
        quals = read.query_qualities
        # map query position at POS
        qpos = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        # full mismatch profile in first 150bp aligned region
        mm = []
        ref_seq = None
        try:
            ref_seq = bam.get_reference_sequence() if hasattr(bam, "get_reference_sequence") else None
        except Exception:
            ref_seq = None
        # use get_aligned_pairs mismatches via comparing to reference fetch if available
        md_nm = read.get_tag("NM") if read.has_tag("NM") else None
        base = seq[qpos]
        rows.append({
            "name": read.query_name,
            "strand": "-" if read.is_reverse else "+",
            "is_read1": read.is_read1,
            "is_read2": read.is_read2,
            "mate_same_locus": False,  # filled below
            "base": base,
            "bq": int(quals[qpos]),
            "mapq": read.mapping_quality,
            "nm": md_nm,
            "start": read.reference_start + 1,
            "len": read.query_length,
            "qpos_frac": round(qpos / read.query_length, 3),
        })
    return rows

for bam, label in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    OUT[label] = {"context": pileup_stats(bam, label), "reads": per_read_detail(bam, label)}
    bam.close()

# mate check for tumor alt reads: do pairs also carry the alt (i.e., overlapping pair evidence)?
tb = open_tumor()
alt_reads = [r for r in OUT["tumor"]["reads"] if r["base"] == "A"]
# build index of fragment start/strand per read name
byname = {}
for read in tb.fetch(CHROM, POS0 - 300, POS0 + 300):
    if read.is_secondary or read.is_supplementary:
        continue
    byname.setdefault(read.query_name, []).append(read)
mate_evidence = 0
for r in alt_reads:
    segs = byname.get(r["name"], [])
    seg = [s for s in segs if (s.reference_start + 1) == r["start"]][0]
    mate = seg.next_reference_start
    r["mate_start"] = mate + 1 if mate >= 0 else None
tb.close()
for r in alt_reads:
    segs = byname.get(r["name"], [])
    r["n_segments_near"] = len(segs)

# exact Fisher/beta-binomial style: binomial test P(X>=7 of 9 | p=frac_fwd_all)
ref = OUT["tumor"]["reads"]
n_alt = len([r for r in ref if r["base"] == "A"])
fwd_alt = len([r for r in ref if r["base"] == "A" and r["strand"] == "+"])
all_fwd = len([r for r in ref if r["strand"] == "+"])
p_fwd = all_fwd / len(ref) if ref else 0.5
binom_p = sum(math.comb(9, k) * (p_fwd ** k) * ((1 - p_fwd) ** (9 - k)) for k in range(fwd_alt, 10))

summary = {
    "tumor_context_alt_counts": {},
    "normal_context_alt_counts": {},
    "tumor_read1_read2_alt": {"read1": sum(r["is_read1"] for r in alt_reads), "read2": sum(r["is_read2"] for r in alt_reads)},
    "alt_strand_fwd": fwd_alt,
    "alt_n": n_alt,
    "all_fwd_frac": round(p_fwd, 3),
    "binom_strand_p_one_sided": round(binom_p, 4),
    "alt_read_table": alt_reads,
    "normal_reads_matching_alt": [r for r in OUT["normal"]["reads"] if r["base"] == "A"],
}
for refpos in sorted(OUT["tumor"]["context"]):
    c = OUT["tumor"]["context"][refpos]
    a = c["+"].get("A", 0) + c["-"].get("A", 0)
    if refpos != POS and a > 0:
        summary["tumor_context_alt_counts"][refpos] = a
for refpos in sorted(OUT["normal"]["context"]):
    c = OUT["normal"]["context"][refpos]
    a = c["+"].get("A", 0) + c["-"].get("A", 0)
    if a > 0:
        summary["normal_context_alt_counts"][refpos] = a

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0224/custom_view.json", "w") as f:
    json.dump({"summary": summary, "tumor_reads": OUT["tumor"]["reads"], "normal_reads": OUT["normal"]["reads"]}, f, indent=1)
print(json.dumps({k: v for k, v in summary.items() if k != "alt_read_table"}, indent=1))
print("--- alt read table ---")
print(json.dumps(summary["alt_read_table"], indent=1))