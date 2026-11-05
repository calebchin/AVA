import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 136370294, "C", "T"  # 1-based
out = {"tumor": [], "normal": []}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    for r in bam.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.mapping_quality < 20:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        try:
            qpos = r.get_reference_positions(full_length=True).index(POS - 1)
        except ValueError:
            continue
        base = seq[qpos]
        rec = {
            "qname": r.query_name,
            "strand": "-" if r.is_reverse else "+",
            "mq": r.mapping_quality,
            "bq": r.query_qualities[qpos] if r.query_qualities is not None else None,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "is_dup": r.is_duplicate,
            "mate_same_pos": None,
            "read_len": r.infer_query_length(),
            "dist_end": min(qpos, len(seq) - 1 - qpos),
            "base": base,
        }
        if base == ALT:
            # check if mate overlaps the locus and what the mate says
            mate = bam.mate(r)
            mate_info = "no_mate"
            if mate is not None and not mate.is_unmapped:
                try:
                    mq2 = mate.get_reference_positions(full_length=True).index(POS - 1)
                    mate_info = str(mate.query_sequence[mq2])
                except Exception:
                    mate_info = "mate_not_overlapping"
            rec["mate_base_at_locus"] = mate_info
        out[name].append(rec)

tumor_alt = [r for r in out["tumor"] if r["base"] == ALT]
tumor_ref = [r for r in out["tumor"] if r["base"] != ALT]
summary = {
    "tumor_alt_reads": tumor_alt,
    "tumor_alt_by_qname": dict(collections.Counter(r["qname"] for r in tumor_alt)),
    "tumor_alt_start_pairs": collections.Counter(
        (r["strand"], rec_start := r["qname"]) for r in tumor_alt),
    "normal_alt_reads": [r for r in out["normal"] if r["base"] == ALT],
    "normal_depth_mq20": len(out["normal"]),
    "tumor_mismatches_on_alt_reads_excl_variant": sorted(
        (r["qname"], r["nm"]) for r in tumor_alt),
}
print(summary)