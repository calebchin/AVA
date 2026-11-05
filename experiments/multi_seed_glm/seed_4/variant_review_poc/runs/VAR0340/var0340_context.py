#!/usr/bin/env python
"""VAR0340 custom views v2: per-position, tumor vs normal-consensus.

For every position within +/-W of the locus, take the most common base among
primary normal reads as the local "reference" (both samples share the same
reference allele in matched WGS short-read data) and report positions where the
tumor disagrees in >20% of its overlapping primary reads with support >=5 reads.
This detects a divergent haplotype / broad misalignment, as distinct from the
single candidate SNV. Output: JSON --out.
"""
import argparse, json, sys
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access


def profile(bam, chrom, pos1, W):
    pos0 = pos1 - 1
    lo, hi = pos0 - W, pos0 + W + 1
    per_pos = defaultdict(lambda: defaultdict(int))
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=13, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            per_pos[p][aln.query_sequence[qpos].upper()] += 1
    return per_pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    W = 60
    cons = {}
    bn = bam_access.open_normal()
    nper = profile(bn, a.chrom, a.pos, W); bn.close()
    for p, c in nper.items():
        if sum(c.values()) >= 5:
            cons[p] = max(c.items(), key=lambda kv: kv[1])[0]
    bt = bam_access.open_tumor()
    tper = profile(bt, a.chrom, a.pos, W); bt.close()
    hotspots = []
    for p, c in sorted(tper.items()):
        if p not in cons or sum(c.values()) < 5:
            continue
        refb = cons[p]
        total = sum(c.values())
        refc = c.get(refb, 0)
        if total - refc >= 5 and (total - refc) / total > 0.20:
            other = max(((b, n) for b, n in c.items() if b != refb), key=lambda kv: kv[1])
            hotspots.append(dict(pos=p + 1, ref_consensus=refb, tumor_minor_base=other[0],
                                 n=other[1], total=total, frac=round(other[1] / total, 3)))
    site = tper.get(a.pos - 1, {})
    out = dict(variant_id="VAR0340", locus=f"{a.chrom}:{a.pos}", ref=a.ref.upper(), alt=a.alt.upper(),
               window_half=W, min_normal_depth=5,
               tumor_hotspots_vs_normal_consensus=hotspots,
               tumor_base_counts_at_site=dict(site),
               normal_base_counts_at_site=dict(nper.get(a.pos - 1, {})),
               n_window_positions_with_normal_depth5_plus=len(cons))
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"variant ref(consensus) at locus in normal: {cons.get(a.pos - 1)}; tumor counts at locus: {dict(site)}")
    print(f"tumor positions disagreeing with normal consensus (>20%, >=5 reads): {len(hotspots)}")
    for h in hotspots[:30]:
        print("   ", h)


if __name__ == "__main__":
    main()