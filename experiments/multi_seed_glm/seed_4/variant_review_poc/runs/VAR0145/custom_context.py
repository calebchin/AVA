import sys, os, json
from math import comb
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr21", 36348253, "A", "G"

out = {}

# Binomial: chance of >=5 alt-supporting sequencing errors out of 57 depth, per-base error ~ BQ42 (~1e-4)
# approximate per-base err 10^-4 -> negligible; record a formal upper bound for normal instead.
n, k = 90, 0
# 95% upper bound on germline VAF given 0/90:
upper = 1 - 0.05 ** (1 / 90)
out["normal_germline_vaf_95_upper"] = round(upper, 5)

def local_profile(bam, label):
    prof = {}
    near = []  # per-read: (qname, mismatches list within +-20 bp window, other)
    for r in bam.fetch(CHROM, POS - 5, POS + 5):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # position of POS in read
        for refpos, qpos in r.get_aligned_pairs(matches_only=False):
            if refpos is None or qpos is None:
                continue
            if refpos + 1 == POS:
                base = seq[qpos] if r.query_sequence else None
                prof[base] = prof.get(base, 0) + 1
                break
        # mismatch context within +-20bp using get_forward_transformed? simpler: compare to reference? skip; use NM tags of alt reads only
    out[label + "_base_profile_pm5"] = prof

    # per-read mismatch context for reads carrying ALT
    ctx = []
    for r in bam.fetch(CHROM, POS, POS + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if r.query_sequence is None:
            continue
        pairs = dict((rp, qp) for rp, qp in r.get_aligned_pairs(matches_only=False) if rp is not None and qp is not None)
        if POS - 1 not in pairs:
            continue
        qp = pairs[POS - 1]
        if seq[qp] != ALT and seq[qp] != REF:
            continue
        if seq[qp] == ALT:
            # count mismatches vs reference cannot be done without reference FASTA (not allowed);
            # use MD tag if present
            md = None
            try:
                md = r.get_tag("MD")
            except KeyError:
                md = None
            nm = None
            try:
                nm = r.get_tag("NM")
            except KeyError:
                nm = None
            ctx.append({
                "qname": r.query_name[:20],
                "strand": "-" if r.is_reverse else "+",
                "mate_alt": None,
                "md": str(md) if md is not None else None,
                "nm": nm,
                "mapq": r.mapping_quality,
                "start": r.reference_start + 1,
                "insert_size": r.template_length,
            })
    out[label + "_alt_read_md"] = ctx

local_profile(bam_access.open_tumor(), "tumor")
local_profile(bam_access.open_normal(), "normal")

# alt read fragment overlap: same template? check mate positions and whether mate overlaps site with ref/alt
tb = bam_access.open_tumor()
mate_info = []
for r in tb.fetch(CHROM, POS - 1, POS):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    pairs = dict((rp, qp) for rp, qp in r.get_aligned_pairs(matches_only=False) if rp is not None and qp is not None)
    if POS - 1 not in pairs:
        continue
    qpos = pairs[POS - 1]
    if r.query_sequence[qpos] != ALT:
        continue
    mate = None
    try:
        m = r.get_tag("MQ") if r.has_tag("MQ") else None
    except Exception:
        m = None
    mate_info.append({
        "qname": r.query_name,
        "tlen": r.template_length,
        "next_ref_start": r.next_reference_start + 1,
        "mate_mapq": m,
        "read1": r.is_read1,
    })
out["tumor_alt_mates"] = mate_info

# distinct templates carrying alt on BOTH mates (read-through confirmation)
names = [t["qname"] for t in mate_info]
out["tumor_alt_template_names"] = names
out["tumor_alt_distinct_templates"] = len(set(names)) - len(names) == 0

with open("extra_evidence.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))