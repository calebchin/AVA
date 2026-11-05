#!/usr/bin/env python
"""VAR0324 supplemental #3: per-column base composition by read group.

No reference FASTA needed: for each reference column within +/-150 bp of the
locus, tabulate bases separately for
  group T-alt : tumor reads carrying C at the candidate position
  group T-ref : tumor reads carrying G at the candidate position
  group N     : normal reads carrying G at the candidate position
For each group and column we report counts of non-consensus bases, so we can
see whether the tumor-alt group carries a coherent alt haplotype (several
columns where ~100% of T-alt reads agree on one base while T-ref/N reads
agree on another) vs scattered noise.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 85626698, "G", "C"
POS0 = POS1 - 1
FLANK = 150
LO, HI = POS0 - FLANK, POS0 + FLANK


def groups(bam):
    """One pass: read name -> (base at locus); then per-column bases per read."""
    locus_base = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            locus_base[a.query_name] = a.query_sequence[q].upper()
    cols = {}
    for col in bam.pileup(CHROM, LO, HI, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (LO <= p < HI):
            continue
        per = collections.defaultdict(list)
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            g = locus_base.get(a.query_name)
            if g is None:
                continue
            if a.query_name in locus_base:
                key = f"T-{g}"  # tumor reads keyed by their base (G or C)
            else:
                key = "N"
            per[key].append(a.query_sequence[q].upper())
        cols[p] = per
    return locus_base, cols


def summarize(cols, key):
    """For group key, at each column: n reads, and counts of non-majority bases."""
    res = {}
    for p, per in sorted(cols.items()):
        bases = per.get(key, [])
        if len(bases) < 8:
            continue
        c = collections.Counter(bases)
        n = len(bases)
        maj, mj = c.most_common(1)[0]
        nonmaj = {b: k for b, k in c.items() if b != maj}
        res[p - POS1] = dict(n=n, majority=maj, nonmaj=nonmaj,
                             pct_nonmaj=round(1 - mj / n, 3))
    return res


def main():
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    tb = tcols = nt = None
    tb, tcols = bt_locus = groups(bt)
    nb, ncols = groups(bn)
    bt.close(); bn.close()
    # sanity: locus base split
    print("TUMOR locus base counts:", dict(collection := _cnt(tb.values())))
    print("NORMAL locus base counts:", dict(_cnt(nb.values())))
    res = {}
    for tag, cols in (("tumor", tcols), ("normal", ncols)):
        res[tag] = {}
        for key in (sorted({k for p, per in cols.items() for k in per})):
            res[tag][key] = summarize(cols, key)
    # columns where T-C group is nearly unanimous on a single base while T-G group
    # (and normal) differ -> candidate haplotype sites
    flags = []
    tc = res["tumor"].get("T-C", {})
    tg = res["tumor"].get("T-G", {})
    nn = res["normal"].get("N", {})
    for d, info in tc.items():
        if d == 0:
            continue
        if info["pct_nonmaj"] >= 0.9 and len(info["nonmaj"]) == 1:
            ginfo = tg.get(d, {})
            ninfo = nn.get(d, {})
            flags.append(dict(offset=d, base=info["nonmaj"].most_common(1)[0][0] if hasattr(info["nonmaj"], "most_common") else list(info["nonmaj"].keys())[0],
                              altgrp_n=info["n"], refgrp_majority=ginfo.get("majority"),
                              refgrp_n=ginfo.get("n"), normal_majority=ninfo.get("majority"),
                              normal_n=ninfo.get("n")))
    print("columns where T-C reads >=90% agree on a single non-majority base:")
    for f in sorted(flags, key=lambda x: x["offset"]):
        print("  ", f)
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0324/group_columns.json", "w") as fh:
        json.dump(res, fh)


def _cnt(vals):
    c = collections.Counter(vals)
    return c
cnt = _cnt

if __name__ == "__main__":
    main()