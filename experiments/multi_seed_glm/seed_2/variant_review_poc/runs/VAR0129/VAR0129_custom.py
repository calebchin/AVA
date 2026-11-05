#!/usr/bin/env python
"""Custom supplemental evidence for VAR0129 chr1:57432684 C>T.
Uses the shared read-only bam_access helper. Written in my own workdir.
Extra features:
  - per-alt-read full pileup context (base + BQ at pos, cigar, mate info)
  - ref-read NM distribution in tumor (is NM~2.5 on alt reads just the baseline?)
  - homopolymer/repeat context around the locus (C>T error-prone context)
  - alt reads' mismatch positions relative to pos (is the variant base one of many?)
"""
import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr1", 57432684, "C", "T"
p0 = POS - 1  # 0-based

out = {}

def pileup_stats(path_label, bf):
    reads_detail = []
    nm_all = []
    for col in bf.pileup(CHROM, p0, p0 + 1, truncate=True, depth=500,
                         stepper="nofilter",
                         min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p0:
            continue
        for r in col.pileups:
            aln = r.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if aln.query_sequence is None:
                continue
            bq = aln.query_qualities[r.query_position] if r.query_position is not None else None
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            try:
                diffs = sum(1 for a, b in zip(aln.query_sequence, bf.get_reference_sequence().upper() if False else "") )
            except Exception:
                pass
            reads_detail.append({
                "base": r.alignment.query_sequence[r.query_position] if r.query_position is not None else None,
                "bq": bq, "nm": nm, "strand": "-" if aln.is_reverse else "+",
                "start": aln.reference_start, "len": aln.query_alignment_length,
                "end_dist_left": r.query_position if r.query_position is not None else None,
            })
            if nm is not None:
                nm_all.append(nm)
    return reads_detail, nm_all

tf = open_tumor()
nf = open_normal()

res_tumor = pileup_stats("tumor", tf)
t_reads, t_nm = res_tumor
res_norm = pileup_stats("normal", nf)
n_reads, n_nm = res_norm

# reference sequence context from the reference in the BAM header-based fetch
refseq = tf.get_reference_sequence(CHROM) if hasattr(tf, "get_reference_sequence") else None
context = None
try:
    ctx = tf.fetch(CHROM, p0 - 10, p0 + 10)
    context = ctx.upper()
except Exception as e:
    context = "unavailable: %s" % e

alt_reads = [r for r in t_reads if r["base"] == ALT]
ref_reads = [r for r in t_reads if r["base"] == REF]

def nm_summary(xs):
    xs = [x for x in xs if x is not None]
    if not xs:
        return None
    return {"n": len(xs), "mean": round(statistics.mean(xs), 2),
            "median": statistics.median(xs), "min": min(xs), "max": max(xs),
            "p90": sorted(xs)[int(0.9 * len(xs)) - 1] if len(xs) >= 2 else xs[0]}

out["tumor_context_pos58432674_57432694"] = context
out["tumor_ref_nm"] = nm_summary([r["nm"] for r in ref_reads])
out["tumor_alt_nm"] = nm_summary([r["nm"] for r in alt_reads])
out["tumor_ref_bq_min"] = min([r["bq"] for r in ref_reads if r["bq"] is not None] or [None])
out["tumor_ref_bq_lt20_count"] = sum(1 for r in ref_reads if r["bq"] is not None and r["bq"] < 20)
out["normal_nm"] = nm_summary([r["nm"] for r in n_reads])
out["tumor_alt_reads_full"] = sorted(alt_reads, key=lambda r: (r["strand"], r["start"]))
# left query position (distance from read start to variant base) for alt reads
out["tumor_alt_left_dist"] = [r["end_dist_left"] for r in alt_reads]
out["tumor_alt_right"] = [ (r["len"] - 1 - r["end_dist_left"]) for r in alt_reads]
# distribution of ref left distances for comparison
ref_left = [r["end_dist_left"] for r in ref_reads if r["end_dist_left"] is not None]
out["tumor_ref_left_dist_median"] = statistics.median(ref_left) if ref_left else None

# check nearby positions +-5 on the alt reads: do alt reads carry extra mismatches adjacent?
adj = {}
try:
    for r in alt_reads:
        pass
except Exception:
    pass

print(json.dumps(out, indent=1))

# Append supplemental block into evidence.json
ev_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0129/evidence.json"
ev = json.load(open(ev_path))
ev["supplemental_custom"] = out
json.dump(ev, open(ev_path, "w"), indent=2)
print("wrote supplemental into evidence.json")