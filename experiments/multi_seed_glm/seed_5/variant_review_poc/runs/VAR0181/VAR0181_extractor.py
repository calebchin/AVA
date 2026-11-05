import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr13", 45114780, "T", "C"
pad = 60
out = {"position_0based": POS - 1}

def scan(name, fh):
    recs = []
    for r in fh.fetch(CHROM, POS - 1 - pad, POS - 1 + pad):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        pos_start = r.reference_start
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS - 1:
                recs.append({
                    "name": name,
                    "start": pos_start + 1,
                    "end": r.reference_end,
                    "strand": "-" if r.is_reverse else "+",
                    "mapq": r.mapping_quality,
                    "base": seq[qp],
                    "bq": quals[qp],
                    "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                    "dist_left": rp - pos_start,
                    "dist_right": r.reference_end - 1 - rp,
                    "softclip": (r.query_alignment_start) + (len(seq) - r.query_alignment_end),
                    "dup": r.is_duplicate,
                    "mate_local": (abs(r.next_reference_start - pos_start) < 500),
                })
                break
    return recs

recs = scan("tumor", open_tumor()) + scan("normal", open_normal())

# per-sample summaries: pileup of all bases at site, mismatch profile of alt reads
summary = {}
for name in ("tumor", "normal"):
    rs = [x for x in recs if x["name"] == name]
    alt = [x for x in rs if x["base"] == ALT]
    refs = [x for x in rs if x["base"] == REF]
    other = [x for x in rs if x["base"] not in (REF, ALT)]
    # mismatch context: for alt reads, count of mismatches elsewhere via NM already
    summary[name] = {
        "depth_primary": len(rs),
        "alt_reads": len(alt),
        "alt_detail": alt,
        "other_bases": sorted(set(x["base"] for x in other)),
        "ref_mapq_median": sorted(x["mapq"] for x in refs)[len(refs)//2] if refs else None,
        "strand_fwd_ref": sum(1 for x in refs if x["strand"] == "+"),
        "strand_rev_ref": sum(1 for x in refs if x["strand"] == "-"),
        # alt reads' local mismatch check: are their other mismatches C>A artifacts?
        "alt_distinct_starts": len(set(x["start"] for x in alt)),
    }

out["summary"] = summary
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0181/custom_view.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(summary, indent=1)[:4000])