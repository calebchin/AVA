import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 52328800, "G", "T"
out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    refNMs, nonalt_mismatch_at_locus = [], {"A":0,"C":0,"G":0,"T":0}
    fwd = rev = 0
    for r in f.fetch(CHROM, POS-1, POS):
        if r.is_unmapped: continue
        seq = r.query_sequence
        if seq is None: continue
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if nm is not None: refNMs.append(nm)
        # base at locus
        pos_off = r.get_reference_positions(full_length=False)
        # find index
        try:
            i = list(r.get_reference_positions()).index(POS-1)
            qpos = i
            b = seq[qpos]
        except ValueError:
            b = None
        q = r.query_qualities
        if b:
            nonalt_mismatch_at_locus[b] += 1
            # strand
        if r.is_reverse: rev += 1
        else: fwd += 1
    out[name] = {
        "reads": fwd+rev,
        "nm_median": statistics.median(refNMs) if refNMs else None,
        "nm_mean": round(statistics.mean(refNMs),2) if refNMs else None,
        "nm_gt3": sum(1 for n in refNMs if n>3) if refNMs else None,
        "base_counts_all_reads": dict(nonalt_mismatch_at_locus),
    }
    f.close()

# local sequence context from reference (via tumor fetch region consensus of refs)
f = open_tumor()
for r in f.fetch(CHROM, POS-21, POS+20):
    if not r.is_reverse and not (r.mapping_quality < 60):
        pass
    break
# instead get reference from a read covering locus using get_reference_sequence alignment
# Simpler: print ref bases around locus from reads
ctx = None
for r in f.fetch(CHROM, POS-11, POS):
    try:
        i = list(r.get_reference_positions()).index(POS-1)
    except ValueError:
        continue
    s = r.query_sequence
    if i >= 10:
        ctx = s[i-10:i+11]
        break
out["local_ctx_ref_center"] = ctx
f.close()
import os
print(json.dumps(out, indent=1))
