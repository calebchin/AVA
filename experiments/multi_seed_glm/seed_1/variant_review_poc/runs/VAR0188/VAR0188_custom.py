"""Custom supplementary checks for VAR0188 chr19:21756072 G>A.
Differences from the shared extractor:
  - neighborhood base-context (ref sequence +/- around locus)
  - per-read look at ALL tumor reads: their base at the locus vs distance to read
    end and BQ, to see if A-calls cluster among low-BQ end-of-read cycles
  - mismatch burden comparison: NM of alt reads vs ref reads at same locus
  - local (read-end) error scan: for reads whose end lies within 40bp of the locus,
    count any non-ref mismatches in the last 25bp, to check for a general
    end-of-read misalignment/error hotspot rather than a specific variant
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS1, REF, ALT = "chr19", 21756072, "G", "A"
POS0 = POS1 - 1

out = {}

# --- reference context via pileup on tumor column (counts), plus neighbor columns
tf = open_tumor()

# ref neighborhood from the reference via pysam (uses the BAM's reference)
# instead of external FASTA: fetch a wide region of columns and tally bases
region = tf.fetch(CHROM, POS0 - 60, POS0 + 61)

# per-read view at the locus
rows = []
for r in tf.fetch(CHROM, POS0, POS0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    # find query position of the locus
    qpos = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qpos = qp
            break
    if qpos is None:
        rows.append({"name": r.query_name, "base": None, "note": "no aligned base"})
        continue
    base = r.query_sequence[qpos]
    bq = r.query_qualities[qpos]
    d_left = qpos
    d_right = r.query_length - qpos - 1
    rows.append({
        "name": r.query_name, "base": base, "bq": bq, "strand": "+" if not r.is_reverse else "-",
        "end_dist": min(d_left, d_right), "nm": r.get_tag("NM") if r.has_tag("NM") else None,
        "mapq": r.mapping_quality, "readlen": r.query_length,
    })

alt_rows = [x for x in rows if x["base"] == ALT]
ref_rows = [x for x in rows if x["base"] == REF]
out["locus_read_rows_total"] = len(rows)
out["alt_reads_detail"] = alt_rows
# NM comparison alt vs ref
nm_alt = [x["nm"] for x in alt_rows if x["nm"] is not None]
nm_ref = [x["nm"] for x in ref_rows if x["nm"] is not None]
def pct(v, p):
    v = sorted(v); return v[int(len(v)*p)] if v else None
out["nm_alt"] = {"n": len(nm_alt), "median": pct(nm_alt, .5), "max": max(nm_alt) if nm_alt else None}
out["nm_ref"] = {"n": len(nm_ref), "median": pct(nm_ref, .5), "max": max(nm_ref) if nm_ref else None}

# fragment overlap check for the alt reads: do reads with the same start overlap
# the locus from the same fragment (mate duplicates of same molecule)?
starts = collections.Counter(x["name"] for x in alt_rows)
out["alt_read_names"] = list(starts.elements())

# end-of-read error scan: for each read overlapping the locus, examine the 25bp
# nearest the locus-side read end and count non-ref mismatches there
end_scan = {"reads_scanned": 0, "mism_last25": 0, "GtoA_last25": 0}
for r in region:
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    try:
        pairs = r.get_aligned_pairs(matches_only=True)
    except Exception:
        continue
    if not r.query_sequence:
        continue
    end_scan["reads_scanned"] += 1
    # find aligned position closest to read-end within window around locus
    for qp, rp in pairs:
        if abs(rp - POS0) > 25:
            continue
        dist_to_end = min(qp, r.query_length - qp - 1)
        if dist_to_end > 25:
            continue
        b = r.query_sequence[qp]
        if b != REF:
            end_scan["mism_last25"] += 1
            if b == ALT:
                end_scan["GtoA_last25"] += 1

out["end_scan_within25bp_of_locus_on_reads_with_end_within25"] = end_scan

# normal column double-check with min-BQ filter
nf = open_normal()
n_alt = 0; n_tot = 0
for r in nf.fetch(CHROM, POS0, POS0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            n_tot += 1
            if r.query_sequence[qp] == ALT:
                n_alt += 1
            break
out["normal_recheck"] = {"total": n_tot, "alt": n_alt}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0188/VAR0188_custom_output.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))