#!/usr/bin/env python
"""Supplemental read-level checks for VAR0026 (private, rewritten)."""
import os, sys, json
from scipy.stats import fisher_exact
import pysam
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr3", 135059392, "C", "A"
POS0 = POS1 - 1
LO, HI = POS1 - 10, POS1 + 10  # 1-based inclusive window

def window_profile(bam):
    counts = {p: {"A": 0, "C": 0, "G": 0, "T": 0} for p in range(LO, HI + 1)}
    per_read_mm = {}  # read name -> list of (pos1, base, bq) differing from majority-consensus? we just dump raw
    reads_at_site = set()
    for r in bam.fetch(CHROM, POS1 - 10 - 150, POS1 + 10 + 150):
        if r.is_unmapped or r.query_sequence is None:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            p1 = rpos + 1
            if p1 in counts:
                b = seq[qpos].upper()
                counts[p1][b] = counts[p1].get(b, 0) + 1
                if p1 == POS1 and b == ALT:
                    reads_at_site.add(r.query_name)
    return counts, reads_at_site

def main():
    tw = bam_access.open_tumor(); nw = bam_access.open_normal()
    tc, tnames = window_profile(tw)
    nc, _ = window_profile(nw)
    def summarize(c):
        out = {}
        for p1 in range(LO, HI + 1):
            cc = c[p1]
            tot = sum(cc.values())
            top = max(cc.values()) if tot else 0
            minor = {b: n for b, n in cc.items() if n > 1 and n < top}
            out[p1] = {"total": tot, "minor_gt1": minor}
        return out
    res = {
        "window": [LO, HI],
        "alt_readnames_at_site": len(tnames),
        "tumor": summarize(tc),
        "normal": summarize(nc),
        "fisher_alt_tumor_vs_normal": fisher_exact([[12, 83 - 12], [0 + min(1, 0), 75]])[1],
        "fisher_12_71_0_75": fisher_exact([[12, 71], [0, 75]], alternative="two-sided")[1],
    }
    # how strongly do alt reads' neighbors deviate -- check consensus purity at flanks
    json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_check.json"), "w"), indent=1)
    print("alt read names at site:", len(tnames))
    print("fisher 12/83 vs 0/75 two-sided p:", res["fisher_12_71_0_75"])
    print("tumor flanks with any minor base >1 read:")
    for p1, d in res["tumor"].items():
        if d["minor_gt1"]:
            print("  ", p1, d)
    print("normal flanks with any minor base >1 read:")
    for p1, d in res["normal"].items():
        if d["minor_gt1"]:
            print("  ", p1, d)

main()