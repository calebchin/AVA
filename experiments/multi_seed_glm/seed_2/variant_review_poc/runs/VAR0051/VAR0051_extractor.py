#!/usr/bin/env python3
"""Custom supplementary feature pass for VAR0051 (chr4:100597582 T>G).

Copy/extension of the shared extractor: reads both BAMs via the shared read-only
bam_access helper and computes extra per-read features the base report lacked:
  - whether the variant base is each alt read's ONLY mismatch (NM==1, no indels)
  - read length, left/right-end identity of the near-end read
  - overlapping-mate corroboration among the 7 alt reads
  - merged extra-features JSON appended to evidence.json
"""
import sys, json, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # read-only handles

CHROM, POS, REF, ALT = "chr4", 100597582, "T", "G"  # POS 1-based
POS0 = POS - 1

def collect(fh):
    out = []
    for r in fh.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        ref_end = r.reference_end
        if r.reference_start > POS0 or ref_end is None or ref_end <= POS0:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        refpos = r.get_reference_positions()
        idx = refpos.index(POS0) if POS0 in refpos else None
        base = seq[idx] if idx is not None else None
        bq = int(qual[idx]) if (idx is not None and qual is not None) else None
        # mismatches vs reference at other positions
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        indel = any(c[0] in ("I", "D") for c in r.cigartuples or [])
        left = POS0 - r.reference_start
        right = r.reference_end - 1 - POS0
        out.append(dict(name=r.query_name, strand="-" if r.is_reverse else "+",
                        base=base, bq=bq, mapq=r.mapping_quality,
                        left=left, right=right, nm=nm, indel=indel,
                        start=r.reference_start,
                        mate_pos=None if r.next_reference_start is None else r.next_reference_start))
    return out

tumor = collect(open_tumor())
normal = collect(open_normal())

t = [x for x in tumor if x["base"] == ALT]
n_alt = [x for x in normal if x["base"] == ALT]
n_ref = [x for x in normal if x["base"] == REF]

def fisher_2x2(a, b, c, d):
    # two-sided Fisher via hypergeometric
    n = a + b + c + d
    r1, c1 = a + b, a + c
    def p(x):
        return math.comb(r1, x) * math.comb(n - r1, c1 - x) / math.comb(n, c1)
    obs = p(a)
    lo = max(0, c1 - (n - r1)); hi = min(r1, c1)
    return sum(p(x) for x in range(lo, hi + 1) if p(x) <= obs + 1e-9)

pair_p = fisher_2x2(len(t), len([x for x in tumor if x["base"] == REF]),
                    len(n_alt), len(n_ref))

# mate overlap corroboration: do two alt reads come from the same fragment pair?
qnames = [x["name"] for x in t]
mates = {x["name"]: x["mate_pos"] for x in t}

extra = {
    "custom_pass": "VAR0051_extractor.py (workdir copy)",
    "changes_vs_shared_script": "added per-read NM==1/indel check, read-end side identity, mate positions, tumor-vs-normal 2x2 Fisher; nothing in shared scripts was modified",
    "tumor_alt_reads_extra": [
        {"name": x["name"], "strand": x["strand"], "bq": x["bq"], "mapq": x["mapq"],
         "bases_from_left_end": x["left"], "bases_from_right_end": x["right"],
         "nm": x["nm"], "has_indel": x["indel"],
         "only_mismatch_is_variant": (x["nm"] == 1 and not x["indel"]),
         "fragment_start": x["start"], "mate_pos": x["mate_pos"]}
        for x in sorted(t, key=lambda y: y["start"])
    ],
    "tumor_alt_only_mismatch_is_variant": sum(1 for x in t if x["nm"] == 1 and not x["indel"]),
    "tumor_alt_with_indels": sum(1 for x in t if x["indel"]),
    "tumor_alt_distinct_qnames": len(set(qnames)),
    "tumor_alt_distinct_fragment_starts": len(set(x["start"] for x in t)),
    "normal_alt_count_recount": len(n_alt),
    "normal_depth_primary_recount": len([x for x in normal if x["base"] in (REF, ALT)]),
    "two_by_two_tumor_vs_normal_fisher_p": round(pair_p, 6),
    "alt_at_exact_read_end_count": sum(1 for x in t if min(x["left"], x["right"]) == 0),
    "alt_min_dist_to_either_end": min([min(x["left"], x["right"]) for x in t]) if t else None,
}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0051/evidence.json") as f:
    ev = json.load(f)
ev["custom_features"] = extra
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0051/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)

print(json.dumps(extra, indent=2))