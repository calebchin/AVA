#!/usr/bin/env python
"""Derived extra features for VAR0086 (custom copy; not the shared script).

Single fetch per sample spanning pos-3..pos+3 (one remote seek each) to be
gentle with the HTTPS-streamed BAM. Adds: ref-read mismatch (NM) baseline,
alt-read detail (read1/read2, mate start, qpos), binomial p for the normal
alt count, and the local base context as seen in the reads.
Reads only the two alignment files via bam_access.
"""
import json
import statistics as st
from math import lgamma, exp, log

sys_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
import sys
sys.path.insert(0, sys_path)
import bam_access

CHROM, POS1, REF, ALT = "chr4", 68154364, "C", "T"
POS0 = POS1 - 1
PAD = 3


def collect(bam):
    """One fetch of [POS0-3, POS0+4); build per-position columns."""
    cols = {}
    detail = []
    for a in bam.fetch(CHROM, POS0 - PAD, POS0 + PAD + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if not a.query_sequence:
            continue
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        detail.append(dict(ref=a.reference_start or 0, mate=a.next_reference_start,
                           rev=a.is_reverse, nm=nm, mapq=int(a.mapping_quality),
                           r1=a.is_read1, r2=a.is_read2))
        for qpos, refpos in zip(range(len(a.query_sequence)), range(a.reference_start, a.reference_end)):
            if POS0 - PAD <= refpos <= POS0 + PAD and a.query_qualities is not None:
                cols.setdefault(refpos, []).append(
                    dict(base=a.query_sequence[qpos].upper(),
                         bq=int(a.query_qualities[qpos])))
    return cols, detail


def binom_two_sided(k, n, p):
    def lf(x):
        return lgamma(x + 1)
    def pmf(i):
        return exp(lf(n) - lf(i) - lf(n - i) + i * log(p) + (n - i) * log(1 - p))
    obs = pmf(k)
    return min(1.0, sum(min(pmf(i), obs) for i in range(n + 1)))


def summarize(name, cols, detail):
    col = cols.get(POS0, [])
    ref_r = [r for r in col if r["base"] == REF]
    alt_r = [r for r in col if r["base"] == ALT]
    nms_ref = [d["nm"] for d in detail if d["nm"] is not None]
    hist = {str(v): sum(1 for x in nms_ref if x == v) for v in sorted(set(nms_ref))}
    return dict(
        n_base_reads=len(col),
        ref_nm_hist_all_reads=hist,
        context={str(POS1 + d): {b: sum(1 for r in cols.get(POS0 + d, []) if r["base"] == b)
                                 for b in sorted({r["base"] for r in cols.get(POS0 + d, [])})}
                 for d in range(-PAD, PAD + 1)),
        alt_reads=alt_r,
        n_ref=len(ref_r), n_alt=len(alt_r),
    )


def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        cols, detail = collect(bam)
        out[name] = summarize(name, cols, detail)
        bam.close()
    # binomial: probability of seeing 0 alt among 48 normal reads if true VAF = 0.0851
    n_normal_ref = out["normal"]["n_ref"]
    out["normal_zero_alt_binom_p_if_vaf_eq_tumor"] = binom_two_sided(0, n_normal_ref, 0.0851)
    w = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0086/extra_features.json"
    with open(w, "w") as f:
        json.dump(out, f, indent=2, default=str)
    print("wrote", w)


if __name__ == "__main__":
    main()