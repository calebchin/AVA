#!/usr/bin/env python
"""Custom read-level probe for VAR0314 (working-dir copy; does not touch shared scripts).

Uses aln.query_sequence[qpos] (same indexing as get_aligned_pairs) for every read,
so reverse-strand reads are indexed correctly.

Questions answered from reads only:
1. Is the tumor C>A signal at chr5:99029328 isolated, or part of region-wide
   tumor-vs-normal divergence (misalignment/wrong haplotype -> artifact)?
2. NM distribution of ALL primary tumor reads vs ALL primary normal reads at
   the candidate column (do tumor reads carry excess extra mismatches?).
3. Soft-clip / indel burden near the locus.
"""
import sys, os, json, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr5", 99029328
POS0 = POS1 - 1
FLANK = 60

def main():
    res = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        lo, hi = POS0 - FLANK, POS0 + FLANK
        counts = {p: Counter() for p in range(lo, hi + 1)}
        qual_at = {p: [] for p in range(lo, hi + 1)}
        nm_dist = Counter()
        soft = Counter()
        nreads = 0
        for aln in bam.fetch(CHROM, lo, hi + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.query_sequence is None:
                continue
            nreads += 1
            seq = aln.query_sequence.upper()
            quals = aln.query_qualities
            nm = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                pass
            if nm is not None:
                nm_dist[nm] += 1
            sc = sum(l for op, l in (aln.cigartuples or []) if op == 4)
            soft[sc] += 1
            for qp, rp in aln.get_aligned_pairs():
                if rp is None or qp is None:
                    continue
                if lo <= rp <= hi:
                    b = seq[qp]
                    counts[rp][b] += 1
                    if quals is not None:
                        qual_at[rp].append(int(quals[qp]))
        win = {}
        for p in range(lo, hi + 1):
            c = counts[p]
            tot = sum(c.values())
            if tot == 0:
                continue
            dom, domn = c.most_common(1)[0]
            medq = st.median(qual_at[p]) if qual_at[p] else None
            win[p] = dict(tot=tot, dom=dom, dom_frac=round(domn / tot, 3),
                          alt_frac=round(c.get("A", 0) / tot, 3),
                          c_frac=round(c.get("C", 0) / tot, 3),
                          med_dom_bq=medq)
        res[name] = dict(n_reads=nreads, nm_dist=dict(nm_dist), softclip_dist=dict(soft), window=win)
        bam.close()

    ts = res["tumor"]["window"]; ns = res["normal"]["window"]
    print("== summary per sample: n_reads, NM dist, softclip dist")
    for name in ("tumor", "normal"):
        r = res[name]
        print(f"   {name}: n={r['n_reads']} NM={r['nm_dist']} softclip={r['softclip_dist']}")
    print("== candidate column (0-based):")
    print("   tumor:", ts[POS0], "\n   normal:", ns[POS0])
    print("== candidate column reads by base w/ median BQ:")
    divergent = []
    for off in range(-FLANK, FLANK + 1):
        p = POS0 + off
        t, n = ts.get(p), ns.get(p)
        if not t or not n:
            continue
        # tumor-only divergence: normal consensus stable, tumor consensus differs AND
        # normal has little of that allele
        if t["dom"] != n["dom"] and t["alt_frac"] >= 0.8 and (n["dom"] != t["dom"]) and n.get(t["dom"], {}).get("alt_frac", 0) is not None:
            divergent.append((off, t, n))
    # simpler: list offsets where tumor alt_frac(A) > 0.8 but normal A-frac small, or
    # where tumor dom differs from normal dom by a clear margin
    clear = []
    for off in range(-FLANK, FLANK + 1):
        p = POS0 + off
        t, n = ts.get(p), ns.get(p)
        if not t or not n:
            continue
        ta, na = t["c_frac"], n["c_frac"]
        # use per-base frac comparison of the two samples' consensus choice
        if t["dom_frac"] >= 0.8 and n["dom_frac"] >= 0.8 and t["dom"] != n["dom"]:
            clear.append((off, t["dom"], round(t["dom_frac"], 2), n["dom"], round(n["dom_frac"], 2)))
    print("== window offsets where tumor and normal consensus bases BOTH confident but DIFFER:")
    print("   (offset, tumor_dom, tfrac, normal_dom, nfrac):", clear)
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0314/evidence.json") as fh:
        ev = json.load(fh)
    ev["var0314_custom_window"] = res
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0314/evidence.json", "w") as fh:
        json.dump(ev, fh, indent=2, default=str)
    print("evidence.json updated with var0314_custom_window")

if __name__ == "__main__":
    main()