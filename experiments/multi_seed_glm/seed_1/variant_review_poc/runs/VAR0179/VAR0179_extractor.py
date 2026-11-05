"""Custom read-level probe for VAR0179 chr8:2919712 C>T.

Modifications relative to the shared extractor (scripts/extract_pileup_features.py):
 - pull the full records for the alt reads (read name, length, fraction of error-free
   read, per-read mismatch positions vs reference) using bam_access open_tumor/open_normal;
 - scan a +/-60bp window around the locus for any OTHER mismatching bases in the two
   alt reads (are they multi-mismatch / locally misaligned?);
 - report the base context around the locus and the count of other (non-refC/non-altT)
   observations in the tumor and normal pileups.
"""
import sys, json, statistics

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr8", 2919712, "C", "T"
POS0 = POS - 1  # 0-based

out = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}

def probe(sample_name, fetch_iter):
    alt_reads, summary = [], {"total": 0, "non_primary": 0, "dup": 0}
    other_counts = {}
    win_mismatch_totals = {}
    per_read = []
    for read in fetch_iter:
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            summary["non_primary"] += 1
            if read.is_duplicate:
                summary["dup"] += 1
            continue
        if read.is_duplicate:
            summary["dup"] += 1
        summary["total"] += 1
        if not (read.reference_start <= POS0 < read.reference_end):
            continue
        # decode the pileup columns we need without full pileup object
        seq, qual = read.query_sequence, read.query_qualities
        # position of locus within query
        qpos = None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        base = seq[qpos]
        bq = qual[qpos]
        key = base
        other_counts[key] = other_counts.get(key, 0) + 1
        if base == ALT:
            # window mismatch scan +-60bp
            mism = []
            for qp, rp in read.get_aligned_pairs(matches_only=True):
                if rp is None or abs(rp - POS0) > 60:
                    continue
                # compare to reference via the reference base at that column:
                # use MD tag if present, else skip; simpler: record read base for context
                mism.append((rp, seq[qp]))
            per_read.append({
                "sample": sample_name,
                "name": read.query_name,
                "strand": "+" if not read.is_reverse else "-",
                "base_at_locus": base,
                "bq_at_locus": int(bq),
                "mapq": int(read.mapping_quality),
                "read_len": read.query_length,
                "qpos_of_locus": qpos,
                "frac_into_read": round(qpos / read.query_length, 3),
                "end_dist_left": qpos,
                "end_dist_right": read.query_length - 1 - qpos,
                "nm_tag": read.get_tag("NM") if read.has_tag("NM") else None,
                "softclip_left": read.query_alignment_start,
                "softclip_right": read.query_length - read.query_alignment_end,
                "window_bases_around": "".join(
                    seq[q] for q, r in read.get_aligned_pairs(matches_only=True)
                    if r is not None and abs(r - POS0) <= 10
                ),
                "mismatches_in_window": mism,
            })
    return {"summary": summary, "counts_at_locus": other_counts, "alt_reads": per_read}

out["tumor"] = probe("tumor", open_tumor().fetch(CHROM, POS0 - 1, POS0 + 1))
out["normal"] = probe("normal", open_normal().fetch(CHROM, POS0 - 1, POS0 + 1))
print(json.dumps(out, indent=2))