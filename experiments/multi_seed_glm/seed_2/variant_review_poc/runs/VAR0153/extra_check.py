import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr4", 69221312, "C", "G"  # 0-based pos
out = {}
for name, openf in (("tumor", open_tumor), ("normal", open_normal)):
    fh = openf()
    ref_reads = []
    alt_reads = []
    mismatch_pos_hist = {}
    base_at_alt_ref = 0
    for p in fh.pileup(CHROM, POS, POS + 1, min_base_quality=0, stepper="samtools"):
        if p.reference_pos != POS:
            continue
        for r in p.pileups:
            a = r.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_unmapped:
                continue
            if r.is_del or r.is_refskip:
                continue
            try:
                qpos = r.query_position
                base = a.query_sequence[qpos]
                bq = a.query_qualities[qpos]
            except Exception:
                continue
            nm = a.get_tag("NM") if a.has_tag("NM") else None
            rec = {"base": base, "bq": int(bq), "mapq": int(a.mapping_quality),
                   "nm": nm, "strand": "-" if a.is_reverse else "+",
                   "start": int(a.reference_start)}
            if base == ALT:
                alt_reads.append(rec)
            elif base == REF:
                ref_reads.append(rec)
                if nm is not None:
                    mismatch_pos_hist[nm] = mismatch_pos_hist.get(nm, 0) + 1
    out[name] = {
        "ref_n": len(ref_reads),
        "ref_nm_dist": {str(k): v for k, v in sorted(mismatch_pos_hist.items())},
        "ref_bq_med": statistics.median([r["bq"] for r in ref_reads]),
        "alt_n": len(alt_reads),
        "alt_strand": [r["strand"] for r in alt_reads],
        "alt_starts": sorted(set(r["start"] for r in alt_reads)),
        "alt_read_starts": sorted(r["start"] for r in alt_reads),
        "alt_read_positions_rel_center": None,
        "alt_detail": alt_reads,
    }
    # how far alt base is from read center relative to read length
    det = []
    for r in alt_reads:
        pass
print(json.dumps(out, indent=1))
# also: neighborhood mismatch pattern in tumor ref reads at +/- 10bp to see if there is a local error hotspot
