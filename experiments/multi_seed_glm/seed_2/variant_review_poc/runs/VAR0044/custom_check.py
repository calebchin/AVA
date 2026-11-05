#!/usr/bin/env python
"""Extra read-level checks for VAR0044 (my own scratch analysis, run dir only).

Uses bamb_access helper for the two alignment files ONLY (read-only).
Adds: per-alt-read mismatch-position detail (offset from read end) and a
neighborhood scan of mismatches in the 20bp window to see if errors recur at
read ends (systematic-context artifact) or look like a single clean point SNV.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr22", 30118352, "A", "G"
POS0 = POS1 - 1
out = {}

def fetch_reads(bam, chrom, pos0, span):
    for r in bam.fetch(chrom, pos0 - span, pos0 + span + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        yield r

def mismatch_detail(aln, target_pos0):
    """Return (base_at_target, bq, mismatches list of (refpos0, readbase, alt-offset-from-end))"""
    info = {"base": None, "bq": None, "end_dist": None, "mismatches": [], "cigar": [],
            "start": int(aln.reference_start), "end": int(aln.reference_end or -1),
            "is_rev": aln.is_reverse, "mapq": aln.mapping_quality}
    if aln.query_sequence is None:
        return info
    info["cigar"] = [(op, l) for op, l in (aln.cigartuples or [])]
    seq = aln.query_sequence
    for qa, ra in aln.get_aligned_pairs(matches_only=False):
        if ra is None or qa is None:
            continue
        ra = int(ra)
        if ra == target_pos0:
            info["base"] = seq[qa].upper()
            try:
                info["bq"] = int(aln.query_qualities[qa])
            except Exception:
                info["bq"] = None
            info["end_dist"] = min(qa, len(seq) - 1 - qa)
        else:
            if aln.query_qualities is not None and int(aln.query_qualities[qa]) < 30:
                info["mismatches"].append((ra, seq[qa].upper(), min(qa, len(seq) - 1 - qa)))
    return info

def scan(bam, which, span=20):
    rows = {"alt_reads": [], "summary": {"depth": 0, "g_reads": 0, "non_ref": 0,
            "end_cluster_errors": None}}
    reads = list(fetch_reads(bam, CHROM, POS0, span))
    for r in reads:
        d = mismatch_detail(r, POS0)
        if d["base"] is None:
            continue
        rows["summary"]["depth"] += 1
        if d["base"] == ALT:
            rows["alt_reads"].append({
                "strand": "-" if d["is_rev"] else "+", "start": d["start"],
                "mapq": d["mapq"], "bq": d["bq"], "end_dist": d["end_dist"],
                "mismatches_lowbq": d["mismatches"][:20]})
        if d["base"] not in (REF,):
            rows["summary"]["non_ref"] += 1
        if d["base"] == ALT:
            rows["summary"]["g_reads"] += 1
    return rows

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    try:
        out[name] = scan(bam, name)
    finally:
        bam.close()

# also print raw alignments at window for alt reads
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0044/custom_check.json", "w") as fh:
    json.dump(out, fh, indent=1)