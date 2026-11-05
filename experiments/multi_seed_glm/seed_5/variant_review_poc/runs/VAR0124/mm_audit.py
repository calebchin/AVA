#!/usr/bin/env python
"""Map, per tumor read in region: base+BQ at candidate mismatch sites."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bam_access

CHROM = "chr8"
SITES = [73953117, 73953141, 73953142, 73953148, 73953150]  # 1-based
LO, HI = 73953100, 73953170

def main():
    bt = bam_access.open_tumor()
    alns = []
    for aln in bt.fetch(CHROM, LO, HI):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        alns.append(aln)
    bt.close()
    rows = {}
    for site in SITES:
        for i, aln in enumerate(alns):
            # map ref pos -> qpos
            qp = None
            for a, r in aln.get_aligned_pairs(matches_only=True):
                if r == site - 1:
                    qp = a
                    break
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp])
            rows.setdefault(site, []).append((base, bq, aln.query_name, aln.is_reverse, int(aln.reference_start), aln.get_tag("NM") if aln.has_tag("NM") else -1))
    for site in SITES:
        d = {}
        for base, bq, name, rev, st_, nm in rows.get(site, []):
            d.setdefault(base, []).append((bq, name[-12:], rev, st_, nm))
        print(f"site {site}: " + " | ".join(f"{b}: n={len(v)} bqs={sorted(x[0] for x in v)}" for b, v in d.items()))
        for b, v in d.items():
            if b in ("A", "G", "C"):
                for x in v:
                    print(f"   {b} bq={x[0]} rev={x[2]} start={x[3]} NM={x[4]} read={x[1]}")

main()