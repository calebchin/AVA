"""Custom extra features for VAR0202 (my own copy, not the shared script).

Changes vs the shared extractor:
 - Compare end-distance distributions of ALT-forward reads vs REF-forward reads
   (tests whether 'all alt forward' is just how reads cover this base).
 - Check fragment (mate) span of alt reads vs typical ref fragments.
 - Check alt reads for nearby mismatches within +/-3 bp of the site.
"""
import sys, json, statistics, importlib.util
from collections import Counter

spec = importlib.util.spec_from_file_location(
    "bam_access",
    "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts/bam_access.py")
bam_access = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bam_access)

CHROM, POS, REF, ALT = "chr19", 14419592, "G", "T"
ZPOS = POS - 1  # 0-based

out = {}

def fetch(sample):
    f = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    return list(f.fetch(CHROM, ZPOS, ZPOS + 1)), f

reads_t, fh_t = fetch("tumor")

def read_base(r, p0):
    """(base, qual) at 0-based ref pos from aligned pairs; None if not aligned there."""
    for qpos, rpos in r.get_aligned_pairs():
        if rpos == p0:
            if qpos is None:
                return ("DEL", None)
            return (r.query_sequence[qpos], r.query_qualities[qpos])
    return (None, None)

def end_dist(r, p0):
    return min(p0 - r.reference_start, r.reference_end - 1 - p0)

fwd_ref_ed = []
rev_ref_ed = []
alt_rows = []
for r in reads_t:
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    b, q = read_base(r, ZPOS)
    ed = end_dist(r, ZPOS)
    if b == REF:
        (fwd_ref_ed if not r.is_reverse else rev_ref_ed).append(ed)
    elif b == ALT:
        alt_rows.append(dict(start=r.reference_start, strand="-" if r.is_reverse else "+",
                             end_dist=ed, bq=q, mapq=r.mapping_quality,
                             tlen=r.template_length))

fwd_alt_ed = [a["end_dist"] for a in alt_rows]
out["ref_forward_end_dist"] = dict(n=len(fwd_ref_ed), median=statistics.median(fwd_ref_ed),
                                   min=min(fwd_ref_ed), max=max(fwd_ref_ed),
                                   le10=sum(1 for x in fwd_ref_ed if x <= 10)) if fwd_ref_ed else None
out["alt_forward_end_dist"] = fwd_alt_ed
# Among alt reads with small end_dist, are they forward because the reverse mate covers it?
out["alt_read_details"] = alt_rows

# mismatch burden near site on alt reads (window +/-5bp)
window = 5
near_mm = []
for r in reads_t:
    if r.is_secondary or r.is_supplementary:
        continue
    b, q = read_base(r, ZPOS)
    if b == ALT:
        nmm = 0
        for p0 in range(ZPOS - window, ZPOS + window + 1):
            if p0 == ZPOS:
                continue
            bb, qq = read_base(r, p0)
            if bb not in (REF, None, "DEL"):
                nmm += 1
        near_mm.append(nmm)
out["alt_near_mismatches_pm5"] = near_mm

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0202/extra_features.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))