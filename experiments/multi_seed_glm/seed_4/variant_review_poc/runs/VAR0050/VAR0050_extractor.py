import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr16", 7587588, "A", "T"
out = {}
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    rows = fh.pileup(chrom, pos-1, pos, truncate=False, stepper="nofilter", min_base_quality=0)
    col = None
    for pcol in rows:
        if pcol.reference_pos + 1 == pos:
            col = pcol
            break
    if col is None:
        out[name] = {"error": "no pileup column"}; continue
    refn, other = collections.Counter(), collections.Counter()
    nm_ref, nm_alt, bq_alt = [], [], []
    neighbors = collections.Counter()
    alt_reads = []
    for r in col.pileups:
        if r.is_refskip or r.is_del: continue
        read = r.alignment
        q = read.query_sequence[r.query_position]
        if q == ref: refn[q] += 1; nm_ref.append(int(read.get_tag("NM")) if read.has_tag("NM") else -1)
        elif q == alt:
            alt_reads.append({"qname": read.query_name, "strand": "-" if read.is_reverse else "+",
                              "bq": read.query_qualities[r.query_position],
                              "mapq": read.mapping_quality, "nm": int(read.get_tag("NM")) if read.has_tag("NM") else -1,
                              "start": read.reference_start + 1})
        else: other[q] += 1
    # per-read context: for alt reads, show bases and BQs around the site window via get_bases
    nms = sorted(nm_ref)
    n = len(nms)
    out[name] = {
        "depth_col": col.nsegments, "ref": refn[ref], "alt": len(alt_reads),
        "other": dict(other),
        "ref_nm_median": nms[n//2] if n else None, "ref_nm_max": nms[-1] if n else None,
        "ref_nm_mean": round(sum(nms)/n, 2) if n else None,
        "alt_reads": alt_reads,
    }
    # window mismatch check for alt reads: count non-match columns in +/-3bp window
    detail = []
    for ar in alt_reads:
        read = None
        for r in col.pileups:
            if r.alignment.query_name == ar["qname"]:
                read = r.alignment; break
        if read is None: continue
        seq, qual = read.query_sequence, read.query_qualities
        # walk alignments over window
        w = []
        for op, l in read.cigartuples:
            pass
        # simpler: use get_aligned_pairs over window
        starts, ends = [], []
        for ap in read.get_aligned_pairs(matches_only=False):
            if ap[1] is None or ap[0] is None: continue
            rp = ap[1] + 1
            if pos-3 <= rp <= pos+3: w.append((rp, read.query_sequence[ap[0]], qual[ap[0]], seq[ap[0]] == ref))
        detail.append({"qname": ar["qname"], "window": [list(x) for x in w]})
    out[name]["alt_window_detail"] = detail

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0050/custom_check.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
