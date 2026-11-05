import sys, json, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr6", 119669708, "C", "T"
pos0 = POS - 1
refbase = None
res = {}

for fobj, label in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    reads = [r for r in fobj.fetch(CHROM, pos0, pos0+1)]
    mism_offsets = Counter()          # offset of extra mismatches relative to variant (ref coords)
    alt_mismatch_counts = []
    alt_reads_detail = []
    ref_mismatch_reads = 0
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not r.get_aligned_pairs(with_seq=True):
            continue
        mm = []
        for q, rp, rb in r.get_aligned_pairs(with_seq=True):
            if rp is None or q is None or rb is None:
                continue
            b = r.query_sequence[q]
            if b.upper() != rb.upper():
                if rp == pos0:
                    mm.append((rp, "VARIANT", b))
                else:
                    mm.append((rp, b, rb))
        base_here = None
        for q, rp, rb in r.get_aligned_pairs(with_seq=True):
            if rp == pos0 and q is not None:
                base_here = r.query_sequence[q]
        if base_here is None:
            continue
        is_alt = base_here == ALT and refbase in (None, REF)
        if is_alt:
            other = [m for m in mm if not (m[1] == "VARIANT")]
            alt_mismatch_counts.append(len(other))
            for m in other:
                mism_offsets[m[0] - pos0] += 1
            alt_reads_detail.append({
                "query_name": r.query_name, "base": base_here,
                "extra_mm": [(m[0]-pos0, m[1]+"->"+str(m[2])) for m in other],
                "read_len": r.query_alignment_length})
        elif base_here == REF:
            if len(mm) > 0:
                ref_mismatch_reads += 1
    res[label] = {
        "reads_pass": len(alt_reads_detail),
        "alt_extra_mismatches_per_read": alt_mismatch_counts,
        "extra_mm_offset_hist": {str(k): v for k, v in sorted(mism_offsets.items())},
        "ref_reads_with_any_mismatch": ref_mismatch_reads,
    }
    fobj.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0223/custom_context.json", "w") as fh:
    json.dump(res, fh, indent=1)
print(json.dumps(res, indent=1))
