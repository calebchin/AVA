# Extra read-level checks for VAR0196 (chr9:93847244 C>T), derived features only.
import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr9", 93847244, "C", "T"
POS0 = POS1 - 1
out = {"variant_id": "VAR0196", "extra_features": {}}

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def ref_context(bam, chrom, pos0, k=8):
    # local reference context via pysam.FastaFile if available through bam_access
    fa = getattr(bam, "reference_sequence", None)
    try:
        import pysam
        fasta = pysam.FastaFile(getattr(bam_access, "FASTA", None)) if hasattr(bam_access, "FASTA") else None
    except Exception:
        fasta = None
    return None

# 1) pileup around the locus: neighbor non-ref noise in both samples (window +/-25bp)
def window_nonref(bam, chrom, center0, w=25):
    res = {p: {} for p in range(center0 - w, center0 + w + 1)}
    for a in bam.fetch(chrom, center0 - w, center0 + w + 1):
        if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        for qpos, refpos in a.get_aligned_pairs(matches_only=True):
            if center0 - w <= refpos <= center0 + w:
                b = a.query_sequence[qpos]
                res[refpos][b] = res[refpos].get(b, 0) + 1
    return res

for name, bam in (("tumor", bt), ("normal", bn)):
    w = window_nonref(bam, CHROM, POS0)
    # summarize: positions other than the locus where a non-ref base fraction > 2%
    noisy = {}
    for p, c in w.items():
        tot = sum(c.values())
        if not tot or p == POS1:
            continue
        nonmajor = [b for b, n in sorted(c.items(), key=lambda kv: -kv[1])[1:]]
        frac = sum(c.get(b, 0) for b in nonmajor) / tot
        if frac > 0.02:
            noisy[p] = {"counts": c, "nonmajor_frac": round(frac, 4)}
    # locus counts incl. low-BQ reads
    counts = w.get(POS1, {})
    out["extra_features"][name] = {
        "locus_counts_lowBQ": counts,
        "neighbor_positions_nonmajor_gt2pct": noisy,
        "locus_ref_context_neighbors": {p: w.get(p, {}) for p in range(POS1 - 2, POS1 + 3)},
    }

# 2) per-alt-read detail: read1/read2, fragment id, mate position overlap, alt base BQ exact
alt_reads = []
for pile in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="samtools",
                      min_base_quality=0, min_mapping_quality=0):
    if pile.reference_pos != POS0:
        continue
    for rd in pile.pileups:
        a = rd.alignment
        if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate or rd.is_del or rd.is_refskip:
            continue
        b = a.query_sequence[rd.query_position]
        q = a.query_qualities[rd.query_position] if a.query_qualities and rd.query_position is not None else None
        if b == ALT:
            alt_reads.append({
                "qname": a.query_name,
                "read1": a.is_read1, "read2": a.is_read2,
                "reverse": a.is_reverse,
                "bq": q,
                "start": a.reference_start + 1,
                "end": a.reference_end,
                "mate_start": (a.next_reference_start + 1) if a.next_reference_id >= 0 else None,
                "tlen": a.template_length,
                "insert_covering_locus": None,
            })
frags = {}
for r in alt_reads:
    frags.setdefault(r["qname"], []).append(r)
out["extra_features"]["tumor_alt_reads_detail"] = {
    "n": len(alt_reads),
    "unique_qnames": len(frags),
    "qnames_with_both_mates": [k for k, v in frags.items() if len(v) > 1],
    "reads": alt_reads,
}

# 3) ref-read NM baseline at this site (tumor): are ref reads also NM~1 (i.e., NM=1 is just the variant)?
ref_nm = []
for pile in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="samtools",
                      min_base_quality=0, min_mapping_quality=0):
    if pile.reference_pos != POS0:
        continue
    for rd in pile.pileups:
        a = rd.alignment
        if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate or rd.is_del or rd.is_refskip:
            continue
        if a.query_sequence[rd.query_position] == REF:
            ref_nm.append(a.get_tag("NM") if a.has_tag("NM") else None)
out["extra_features"]["tumor_ref_NM"] = {"n": len(ref_nm), "median": st.median(ref_nm) if ref_nm else None,
                                          "mean": round(sum(ref_nm)/len(ref_nm), 2) if ref_nm else None}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0196/evidence_extra.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print("locus_counts_lowBQ tumor:", out["extra_features"]["tumor"]["locus_counts_lowBQ"])
print("locus_counts_lowBQ normal:", out["extra_features"]["normal"]["locus_counts_lowBQ"])
print("noisy tumor:", out["extra_features"]["tumor"]["neighbor_positions_nonmajor_gt2pct"])
print("noisy normal:", out["extra_features"]["normal"]["neighbor_positions_nonmajor_gt2pct"])
print("alt reads n:", len(alt_reads), "unique qnames:", len(frags), "both-mate frags:", len(frags) - len([1 for v in frags.values() if len(v) == 1]))
print("ref NM n/median/mean:", out["extra_features"]["tumor_ref_NM"])