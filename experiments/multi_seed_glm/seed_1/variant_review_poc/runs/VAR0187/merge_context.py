#!/usr/bin/env python
"""Focused derived context for VAR0187: G-ref positions in a +/-10 bp window,
plus a tumor-vs-normal Fisher test on alt counts, merged into evidence.json."""
import os, sys, collections, statistics as st, json
from scipy.stats import fisher_exact

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402

CENTER = 58202096 - 1  # 0-based


def g_ref_profile(bam, chrom, center0, half=10):
    """For each position whose modal base is G (i.e. a G in the reference),
    count non-G calls and the base quality of those miscalls."""
    res = []
    for col in bam.pileup(chrom, center0 - half, center0 + half + 1,
                          min_base_quality=0, max_depth=1_000_000,
                          stepper="nofilter"):
        counts = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            counts[aln.query_sequence[qp].upper()] += 1
        modal, n_modal = counts.most_common(1)[0]
        if modal != "G":
            continue  # not a G-reference position in this window
        bqs = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence[qp].upper() == "G":
                continue
            bqs.append(int(aln.query_qualities[qp]))
        res.append(dict(pos1=col.reference_pos + 1, depth=n_modal,
                        nonG=len(bqs),
                        nonG_bases={k: v for k, v in counts.items() if k != "G"},
                        nonG_bq_median=(round(st.median(bqs), 1) if bqs else None)))
    return res


report_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
with open(report_path) as fh:
    ev = json.load(fh)

ev["derived_context"] = dict(
    window_bp=10,
    method=("positions whose modal base is G (G-reference positions) in "
            "chr3:58202086-58202106; non-G calls counted with base quality"),
    tumor_g_ref_positions=g_ref_profile(open_tumor(), "chr3", CENTER),
    normal_g_ref_positions=g_ref_profile(open_normal(), "chr3", CENTER),
)
_, p_tn = fisher_exact([[ev["tumor"]["alt_count"],
                         ev["tumor"]["primary_depth"] - ev["tumor"]["alt_count"]],
                        [ev["normal"]["alt_count"],
                         ev["normal"]["primary_depth"] - ev["normal"]["alt_count"]]])
ev["derived_context"]["tumor_vs_normal_alt_fisher_p"] = round(float(p_tn), 5)

with open(report_path, "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged derived_context into evidence.json")
print(json.dumps(ev["derived_context"], indent=1))