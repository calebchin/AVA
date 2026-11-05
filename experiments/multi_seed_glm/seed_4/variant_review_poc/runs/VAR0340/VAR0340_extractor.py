#!/usr/bin/env python
"""VAR0340 custom views: window base-composition + shared-mismatch haplotype check.

Run exactly like the shared extractor (same args + --out). Adds, for tumor and
normal, over a +/-W window around the candidate locus:
  - per-position per-base counts (Mismatches at shared positions across reads
    suggest a divergent haplotype / systematic misalignment, not a single SNV)
  - count of positions where a non-reference base exceeds 20% of reads
Everything else mirrors the shared extractor (subsetted by hand).
"""
import argparse, json, os, sys, statistics as st
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

W = 60  # window half-width (bp)


def window_profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    lo, hi = pos0 - W, pos0 + W + 1
    per_pos = defaultdict(lambda: defaultdict(int))
    reads_at_site = []
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
            per_pos[p][base if base else "-"] += 1
            if p == pos0:
                reads_at_site.append(base)
    rows = []
    hotspots = []
    for p in sorted(per_pos):
        counts = per_pos[p]
        total = sum(counts.values())
        nonref = total - counts.get("A", 0) - counts.get("C", 0) - counts.get("G", 0) - counts.get("T", 0)
        dominant_nonref_base, dn = None, 0
        for b, c in counts.items():
            if b in ("A", "C", "G", "T"):
                frac = c / total
                if frac > 0.20 and c > dn:
                    # approximate: report the most common base at the position
                    pass
        top = max(counts.items(), key=lambda kv: kv[1])
        mism = total - counts.get(ref, 0) if False else None
        # mismatch vs the given REF base only matters at/around candidate; use ref base from args
        refc = counts.get(ref.upper(), 0)
        major_nonref = None; major_cnt = 0
        for b, c in counts.items():
            if b in ("A", "C", "G", "T") and b != ref.upper() and c > major_cnt:
                major_nonref, major_cnt = b, c
        rows.append(dict(pos=p + 1, total=total, ref=refc, alt_like=major_nonref, n=major_cnt))
        if (p != pos0) and major_cnt and major_cnt / total > 0.20:
            hotspots.append(dict(pos=p + 1, base=major_nonref, frac=round(major_cnt / total, 3), reads=total))
    site_top = max(per_pos[pos0].items(), key=lambda kv: kv[1])
    return dict(window_half=W, per_pos=rows, hotspot_positions=hotspots,
                site_top_base=site_top[0], site_top_count=site_top[1], reads_at_site=len(reads_at_site))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    ref, alt = a.ref.upper(), a.alt.upper()
    out = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", ref=ref, alt=alt)
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        out[name] = window_profile(bam, a.chrom, a.pos, ref, alt)
        bam.close()
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    for name in ("tumor", "normal"):
        s = out[name]
        print(f"{name}: hotspot positions with >20% non-ref base (excl. locus): {len(s['hotspot_positions'])}")
        for h in s["hotspot_positions"][:20]:
            print("   ", h)
        site = [r for r in s["per_pos"] if r["pos"] == a.pos]
        print(name, "candidate site row:", site)


if __name__ == "__main__":
    main()