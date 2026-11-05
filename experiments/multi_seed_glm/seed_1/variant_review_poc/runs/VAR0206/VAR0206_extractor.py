"""Modified extractor copy for VAR0206.
Adds to the base report (unchanged base features left to evidence.json):
  1. Distribution of end-distance (bp from variant base to nearest read end) for ALL
     reads at the site, so 'end clustering' can be judged against the background.
  2. Site offset within the alt reads (distance from 5'/3' read end explicitly).
  3. Same-position mismatch burden on alt reads: how many other mismatches each alt
     read carries within +/-10bp (local collateral error evidence).
  4. Normal pileup check for the alt allele with any base quality, plus count of
     reads in normal ending exactly 1bp from the site (same artifact mode?).
Everything else identical: same inputs, same locus, out to extra_features.json.
"""
import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos, ref, alt = "chr4", 95717649, "C", "T"
out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0206/extra_features.json"
pos0 = pos - 1  # 0-based

def end_dists(aln):
    """distances from variant 0-based pos to reference start/end of the read span"""
    return (pos0 - aln.reference_start, aln.reference_end - 1 - pos0)

report = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    site_reads = [r for r in f.fetch(chrom, pos0, pos0 + 1) if not r.is_unmapped]
    reads = []
    for r in site_reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        d = r.get_aligned_pairs(matches_only=True, with_seq=False)
        # NOTE: pysam returns pairs as (query_pos, ref_pos)
        refpos = [p[1] for p in d]
        qpos = [p[0] for p in d]
        if pos0 not in refpos:
            continue
        idx = refpos.index(pos0)
        base_at_site = r.query_sequence[qpos[idx]]
        bq_at_site = r.query_qualities[qpos[idx]]
        left, right = end_dists(r)
        # local collateral mismatches within +/-10bp vs reference
        local_mm = 0
        for rp, qp in zip(refpos, qpos):
            if abs(rp - pos0) <= 10:
                if r.query_sequence[qp].upper() != ref.upper() and r.query_sequence[qp].upper() != alt.upper():
                    local_mm += 1
        reads.append({
            "base": base_at_site.upper(),
            "strand": "-" if r.is_reverse else "+",
            "bq": bq_at_site,
            "mapq": r.mapping_quality,
            "left_end_dist": left, "right_end_dist": right,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "local_mm_within_10bp": local_mm,
            "dup": r.is_duplicate,
        })
    primary = [x for x in reads if x["base"] in "ACGTN"]
    alts = [x for x in primary if x["base"] == alt]
    refs = [x for x in primary if x["base"] == ref]
    # end-distance distribution for ALL reads (nearest end)
    all_near = []
    for r in site_reads:
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        l, rr = end_dists(r)
        all_near.append(min(abs(l), abs(rr)))
    all_near.sort()
    n_end1 = sum(1 for x in all_near if x <= 1)
    report[name] = {
        "primary_depth": len(primary),
        "alt_count": len(alts),
        "alt_detail": alts,
        "ref_fwd": sum(1 for x in refs if x["strand"] == "+"),
        "ref_rev": sum(1 for x in refs if x["strand"] == "-"),
        "alt_fwd": sum(1 for x in alts if x["strand"] == "+"),
        "alt_rev": sum(1 for x in alts if x["strand"] == "-"),
        "all_reads_min_end_dist_hist": {
            "n": len(all_near), "end1": n_end1,
            "end2_5": sum(1 for x in all_near if 2 <= x <= 5),
            "end6_30": sum(1 for x in all_near if 6 <= x <= 30),
            "gt30": sum(1 for x in all_near if x > 30),
        },
        "alt_local_mm_within_10bp": [x["local_mm_within_10bp"] for x in alts],
        "ref_local_mm_within_10bp_median": sorted(x["local_mm_within_10bp"] for x in refs)[len(refs)//2] if refs else None,
    }
    f.close()

with open(out_path, "w") as fh:
    json.dump({"variant_id": "VAR0206", "locus": f"{chrom}:{pos} {ref}>{alt}"}, fh)
    json.dump(report, fh, indent=2, default=str)

for name, rep in report.items():
    print(f"== {name} ==")
    print(f"  depth={rep['primary_depth']} ref_fwd/rev={rep['ref_fwd']}/{rep['ref_rev']} alt_fwd/rev={rep['alt_fwd']}/{rep['alt_rev']}")
    h = rep["all_reads_min_end_dist_hist"]
    print(f"  ALL reads dist to nearest read end: n={h['n']} <=1bp:{h['end1']} 2-5bp:{h['end2_5']} 6-30bp:{h['end6_30']} >30bp:{h['gt30']}")
    for a in rep["alt_detail"]:
        print(f"  ALT read: strand={a['strand']} bq={a['bq']} mapq={a['mapq']} leftE={a['left_end_dist']} rightE={a['right_end_dist']} nm={a['nm']} local_mm={a['local_mm_within_10bp']} dup={a['dup']}")