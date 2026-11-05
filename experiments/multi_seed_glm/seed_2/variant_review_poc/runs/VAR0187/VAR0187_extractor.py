#!/usr/bin/env python
# Modified copy of the shared extractor for VAR0187.
# Changes vs. shared script: adds (1) ref-read NM distribution per sample,
# (2) per-alt-read aligned base position along the reference / read-length context,
# (3) alt-read CIGAR op summary at the variant column (indel adjacency check),
# (4) exact base-quality context +/-2bp around the variant on each alt read.
# Everything else is read-only analysis; no verdict is produced here.
import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS1, REF, ALT = "chr3", 58202096, "G", "A"
POS0 = POS1 - 1

def summarize(handle, label):
    ref_reads, alt_reads = [], []
    for r in handle.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.is_duplicate:
            continue
        try:
            qpos = r.get_reference_positions().index(POS0)
        except (ValueError, AttributeError):
            continue
        quals = r.query_qualities
        base = r.query_sequence[qpos] if r.query_sequence else None
        bq = quals[qpos] if quals else None
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rec = {
            "name": r.query_name, "strand": "-" if r.is_reverse else "+",
            "base": base, "bq": bq, "mapq": r.mapping_quality, "nm": nm,
            "read_len": r.query_alignment_length if r.query_alignment_length else 0,
            "end_dist": min(qpos, (r.query_alignment_length or (qpos + 1)) - 1 - qpos),
            "ref_start": r.reference_start + 1,
            "cigar": r.cigarstring,
            # +/-2bp BQ context around the variant base
            "bq_ctx": list(quals[max(0, qpos - 2):qpos + 3]) if quals else None,
            "bq_ctx_avg_site": (
                statistics.mean(quals[max(0, qpos - 2):qpos + 3])
                if quals and len(quals[max(0, qpos - 2):qpos + 3]) == 5 else None),
        }
        if base == REF:
            ref_reads.append(rec)
        elif base == ALT:
            alt_reads.append(rec)
    def dist(vals):
        vals = [v for v in vals if v is not None]
        if not vals:
            return {"n": 0}
        return {"n": len(vals), "median": statistics.median(vals),
                "mean": round(statistics.mean(vals), 3),
                "min": min(vals), "max": max(vals)}
    out = {
        "sample": label,
        "depth_primary": len(ref_reads) + len(alt_reads),
        "ref_nm": dist([x["nm"] for x in ref_reads]),
        "ref_bq": dist([x["bq"] for x in ref_reads]),
        "ref_end_dist": dist([x["end_dist"] for x in ref_reads]),
        "alt_reads": alt_reads,
        "ref_cigar_variants": {},
    }
    # cigar shapes among reads overlapping the site
    shapes = {}
    for x in ref_reads + alt_reads:
        shapes[x["cigar"]] = shapes.get(x["cigar"], 0) + 1
    out["cigar_shapes"] = shapes
    handle.close()
    return out

t = summarize(open_tumor(), "tumor")
n = summarize(open_normal(), "normal")
import json  # noqa: E402
print(json.dumps({"tumor": t, "normal": n}, indent=2))