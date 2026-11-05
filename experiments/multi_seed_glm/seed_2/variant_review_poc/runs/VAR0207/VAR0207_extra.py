"""VAR0207 extra features (own copy; does not modify shared scripts).

Additional views:
  - NM distribution of REF reads at the locus (tumor + normal) for context
  - alt/base mismatch context: mismatch positions in ref reads (are there
    neighboring piles of mismatches suggesting a misaligned region?)
  - alt read ref_start spread statistic and strand-count by exact position
"""
import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402
import pysam  # noqa: E402

CHROM, POS, REF, ALT = "chr10", 52061373, "G", "A"
POS0 = POS - 1

def nm_of(read):
    try:
        return read.get_tag("NM")
    except KeyError:
        return None

def mismatch_profile(read_list, label):
    nm_vals, mm_positions = [], []
    for r in read_list:
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        nm = nm_of(r)
        if nm is None:
            continue
        nm_vals.append(nm)
        # positions (read coordinates) where read base != reference
        try:
            pairs = r.get_aligned_pairs(matches_only=True)
            seq = r.query_sequence
            quals = r.query_qualities
        except Exception:
            continue
        # get_aligned_pairs yields (query_pos, reference_pos) tuples
        for qpos, refpos in pairs:
            if refpos is None or qpos is None:
                continue
            if seq is None or qpos >= len(seq):
                continue
            base = seq[qpos].upper()
            if base != REF and base != ALT:
                mm_positions.append((refpos - POS0, base, quals[qpos] if quals else None))
    n = len(nm_vals)
    out = {
        "label": label,
        "n_primary_reads": n,
        "nm_median": statistics.median(nm_vals) if nm_vals else None,
        "nm_max": max(nm_vals) if nm_vals else None,
        "nm_dist": {},
        "non_variant_mismatches_at_locus_window": sum(1 for p, b, q in mm_positions if abs(p) <= 10 and b not in (REF, ALT)),
    }
    for v in nm_vals:
        out["nm_dist"][v] = out["nm_dist"].get(v, 0) + 1
    return out, mm_positions

def collect(fh):
    reads = []
    for r in fh.fetch(CHROM, POS0, POS):
        reads.append(r)
    return reads

summary = {}
tumor = collect(open_tumor())
normal = collect(open_normal())

def split_alt(reads):
    ref, alt = [], []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        qpos = None
        try:
            for qp, refpos in r.get_aligned_pairs(matches_only=True):
                if refpos == POS0:
                    qpos = qp
                    break
        except Exception:
            continue
        if qpos is None or r.query_sequence is None:
            continue
        base = r.query_sequence[qpos].upper()
        if base == ALT:
            alt.append(r)
        elif base == REF:
            ref.append(r)
    return ref, alt

t_ref, t_alt = split_alt(tumor)
n_ref, n_alt = split_alt(normal)
for sample, reads in (("tumor", tumor), ("normal", normal)):
    _r, _a = split_alt(reads)
    summ, mm = mismatch_profile(_r, f"{sample}_ref_reads")
    # mismatches in ref reads anywhere on the read, within 50bp of locus
    nearby = {}
    for p, b, q in mm:
        if -50 <= p <= 50:
            nearby[f"{p:+d}:{b}"] = nearby.get(f"{p:+d}:{b}", 0) + 1
    summ["ref_read_mismatches_within_50bp"] = nearby
    summary[f"{sample}_ref"] = summ

summary["normal_alt_count_extra_check"] = len(n_alt)
summary["tumor_alt_count_extra_check"] = len(t_alt)
summary["tumor_alt_starts_sorted"] = sorted(r.reference_start for r in t_alt)
summary["tumor_alt_start_span_bp"] = (max(r.reference_start for r in t_alt) - min(r.reference_start for r in t_alt)) if t_alt else None
summary["tumor_alt_read_lengths"] = sorted(set(r.query_length for r in t_alt))

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0207/extra_features.json", "w") as f:
    json.dump(summary, f, indent=2, default=str)
print(json.dumps(summary, indent=2, default=str))