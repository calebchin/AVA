import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr4", 66898924, "G", "A"  # 1-based

out = {"tumor": {}, "normal": {}}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    alt_reads = []
    ref_reads = []
    for r in bam.fetch(CHROM, POS - 1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        pos0 = POS - 1
        # map to query offset
        refpos = r.get_reference_positions()
        qpos = refpos.index(pos0) if pos0 in refpos else None
        base = seq[qpos] if qpos is not None else None
        rec = {
            "qname": r.query_name,
            "flag": r.flag,
            "mate_start": r.next_reference_start + 1 if r.next_reference_start >= 0 else None,
            "start": r.reference_start + 1,
            "end": r.reference_end + 1,
            "strand": "-" if r.is_reverse else "+",
            "read1": r.is_read1,
            "read2": r.is_read2,
            "base": base,
            "bq": (r.query_qualities[qpos] if qpos is not None else None),
            "mapq": r.mapping_quality,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "insert_size": r.template_length,
            "mq_mate": r.mate_quality if hasattr(r, "mate_quality") else None,
        }
        if base == ALT:
            alt_reads.append(rec)
        else:
            ref_reads.append(rec)
    bam.close()

    # are the two alt reads mates of the same fragment?
    alt_names = [x["qname"] for x in alt_reads]
    same_fragment = len(set(alt_names)) < len(alt_names) if alt_names else None
    # mismatches elsewhere in alt reads (NM excluding the alt base)
    # count bases differing from ref across read? approximate: use NM minus 1
    for x in alt_reads:
        x["nm_minus_alt"] = (x["nm"] - 1) if x["nm"] is not None else None
    out[name] = {
        "depth_primary": len(ref_reads) + len(alt_reads),
        "alt_reads": alt_reads,
        "alt_qnames_distinct": sorted(set(alt_names)),
        "alt_same_fragment_pair": same_fragment,
        "n_ref": len(ref_reads),
        "ref_read_mate_starts_of_alts": [x["mate_start"] for x in alt_reads],
    }

# also: do any ref reads in tumor come from the same fragment pairs as alt reads?
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0103/extra_features.json", "w") as f:
    json.dump(out, f, indent=1)