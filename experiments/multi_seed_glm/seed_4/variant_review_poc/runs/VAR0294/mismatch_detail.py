import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 24192915 - 1

bt = bam_access.open_tumor()

def mismatch_list(a):
    """Aligned-base mismatches as (ref_pos, ref_base, read_base, bq), reads on fwd orientation."""
    fwd = a.get_forward_sequence()
    quals = a.query_qualities
    out = []
    for rp, rq, s in a.get_aligned_pairs(matches_only=True, with_seq=False):
        if rq is None or rq >= len(fwd):
            continue
        rbase = bt.header.get_reference_length and None
        out.append((rp, rq))
    return out

recs = []
for col in bt.pileup("chr22", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or pr.query_position is None:
            continue
        recs.append((a, pr.query_position))

summary = []
for a, qpos in recs:
    base = a.query_sequence[qpos].upper()
    mm = []
    fwd = a.get_forward_sequence()
    quals = a.query_qualities
    # MD tag gives mismatches vs reference
    md = a.get_tag("MD") if a.has_tag("MD") else None
    summary.append(dict(qname=a.query_name[:28], start=int(a.reference_start),
                        rev=a.is_reverse, base=base, qpos=qpos,
                        qlen=(a.query_length or len(a.query_sequence)),
                        nm=a.get_tag("NM") if a.has_tag("NM") else None,
                        md=md,
                        cig=str(a.cigarstring)))
print(json.dumps(summary, indent=1))