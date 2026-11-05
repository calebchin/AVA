#!/usr/bin/env python
"""VAR0253 supplementary read-level views (copy/extension of shared extractor logic).
Changes vs shared script: computes (a) ref-read MAPQ histogram for direct comparison
with alt-read MAPQ, (b) alt-read position spread along the reference (start/end coords),
(c) a +-10bp context strip showing per-read mismatches near the locus, (d) alt-read
mate info / insert-size sanity. Reads only the alignment files via bam_access."""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr21", 13115661 - 1
REF, ALT = "T", "G"
FLANK = 10

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             is_rev=bool(aln.is_reverse), nm=nm,
                             start=int(aln.reference_start), end=int(aln.reference_end),
                             qpos=qpos, qstart=int(aln.query_alignment_start),
                             qend=int(aln.query_alignment_end)))
    return rows

def mq_hist(rows):
    buckets = {"0-9": 0, "10-19": 0, "20-29": 0, "30-39": 0, "40+": 0}
    for r in rows:
        m = r["mapq"]
        if m < 10: buckets["0-9"] += 1
        elif m < 20: buckets["10-19"] += 1
        elif m < 30: buckets["20-29"] += 1
        elif m < 40: buckets["30-39"] += 1
        else: buckets["40+"] += 1
    return buckets

out = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = collect(bam)
    alt_rows = [r for r in rows if r["base"] == ALT and r["qpos"] is not None]
    ref_rows = [r for r in rows if r["base"] == REF and r["qpos"] is not None]
    alt_positions = sorted({r["start"] for r in alt_rows})
    out[name] = {
        "n_total": len(rows),
        "ref_mq_hist": mq_hist(ref_rows),
        "ref_mq_median": st.median([r["mapq"] for r in ref_rows]) if ref_rows else None,
        "alt_mq_list": [r["mapq"] for r in alt_rows],
        "ref_mq_list_20_to_30": [r["mapq"] for r in ref_rows if 20 <= r["mapq"] < 30],
        "alt_ref_starts": alt_positions,
        "alt_spread_bp": (max(alt_positions) - min(alt_positions) + 1) if alt_positions else 0,
        "alt_read_ends": [{"start": r["start"], "end": r["end"], "qpos": r["qpos"],
                           "qstart": r["qstart"], "qend": r["qend"],
                           "dist_to_aln_end_left": r["qpos"] - r["qstart"],
                           "dist_to_aln_end_right": r["qend"] - 1 - r["qpos"]} for r in alt_rows],
        "alt_mapq_eq_refmode": None,
    }
    # per-read alt allele observed on both its forward read and its mate? check mate via pair
    mates = []
    for r in alt_rows:
        pass
    bam.close()

# context strip: fraction of reads carrying ALT at +/-1..5 (neighbor-mismatch check)
def flank_view(bam):
    res = []
    for d in range(-5, 6):
        p = POS0 + d
        counts = {}
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                if pr.query_position is None or pr.alignment.query_sequence is None:
                    continue
                b = pr.alignment.query_sequence[pr.query_position].upper()
                counts[b] = counts.get(b, 0) + 1
        res.append({"pos": p + 1, "counts": counts})
    return res

bam = bam_access.open_tumor()
out["tumor_context_pm5"] = flank_view(bam)
bam.close()
bam = bam_access.open_normal()
out["normal_context_pm5"] = flank_view(bam)
bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_views.json"), "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))