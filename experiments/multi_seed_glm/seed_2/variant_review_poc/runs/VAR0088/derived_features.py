import json
import math
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")

from bam_access import open_tumor, open_normal  # noqa: E402

CHROM = "chr15"
POS = 89351520  # 1-based
REF = "T"
ALT = "A"


def end_dist(read, pos0):
    return min(pos0 - read.reference_start, read.reference_end - 1 - pos0)


def survey(handle):
    pos0 = POS - 1
    ref_dists, alt_dists = [], []
    for read in handle.fetch(CHROM, pos0, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        if read.reference_end is None or pos0 < read.reference_start or pos0 >= read.reference_end:
            continue
        qual = read.query_qualities
        seq = read.query_sequence
        if qual is None or seq is None:
            continue
        off = pos0 - read.reference_start
        base = seq[off]
        bq = int(qual[off])
        d = end_dist(read, pos0)
        if base == REF:
            ref_dists.append(d)
        elif base == ALT:
            alt_dists.append(d)
    return ref_dists, alt_dists


def frac(x, dists, n):
    return None if n == 0 else round(sum(1 for d in dists if d <= x) / n, 4)


t_ref, t_alt = survey(open_tumor())
n_ref, n_alt = survey(open_normal())

t_ref_le5 = sum(1 for d in t_ref if d <= 5)
t_alt_le5 = sum(1 for d in t_alt if d <= 5)
p_normal_absent_het = (1.0 - len(t_alt) / float(len(t_ref) + len(t_alt))) ** len(n_ref) if n_ref else None

derived = {
    "derived_tumor_ref_reads": len(t_ref),
    "derived_tumor_alt_reads": len(t_alt),
    "derived_tumor_ref_within_5bp_of_end": t_ref_le5,
    "derived_tumor_ref_frac_within_5bp_of_end": frac(5, t_ref, len(t_ref)),
    "derived_tumor_alt_within_5bp_of_end_fullpass": t_alt_le5,
    "derived_tumor_alt_frac_within_5bp_of_end_fullpass": frac(5, t_alt, len(t_alt)),
    "derived_tumor_ref_within_30bp_of_end": sum(1 for d in t_ref if d <= 30),
    "derived_tumor_ref_frac_within_30bp_of_end": frac(30, t_ref, len(t_ref)),
    "derived_tumor_alt_within_30bp_of_end_fullpass": sum(1 for d in t_alt if d <= 30),
    "derived_alt_end_dist_median_fullpass": sorted(t_alt)[len(t_alt) // 2] if t_alt else None,
    "derived_tumor_vaf_from_counts": round(len(t_alt) / max(1, len(t_ref) + len(t_alt)), 4),
    "derived_normal_ref_reads_seen": len(n_ref),
    "derived_normal_alt_reads_seen": len(n_alt),
    "derived_p_zero_alt_in_normal_if_tumor_vaf_true": (
        None if p_normal_absent_het is None else round(p_normal_absent_het, 8)
    ),
    "derived_p_zero_alt_in_normal_if_germline_het": (
        round(0.5 ** len(n_ref), 10) if len(n_ref) else None
    ),
}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0088/derived_features.json", "w") as fh:
    json.dump(derived, fh, indent=2)
print(json.dumps(derived, indent=2))