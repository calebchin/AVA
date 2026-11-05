#!/usr/bin/env python
"""VAR0228 supplemental: background alt-base (C) error rate across a +-150bp window,
NM/mismatch context of alt reads vs consensus, and details of non-ref/alt reads.
Uses only the two alignment files via bam_access. No verdict emitted.
"""
import argparse, json, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

ap = argparse.ArgumentParser()
ap.add_argument("--chrom", required=True)
ap.add_argument("--pos", required=True, type=int)
ap.add_argument("--ref", required=True)
ap.add_argument("--alt", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
pos0 = a.pos - 1
ref = a.ref.upper(); alt = a.alt.upper()
W = 150
report = {"window_bp": W, "locus": f"{a.chrom}:{a.pos}"}

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    r = {}
    percol = {}
    for col in bam.pileup(a.chrom, pos0 - W, pos0 + W + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        counts = {}
        mqsum = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            mq = aln.mapping_quality
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
            counts.setdefault(b, []).append((mq, bq))
        percol[col.reference_pos + 1] = counts
    # consensus per column
    cons = {}
    for p, counts in percol.items():
        best = max(counts, key=lambda b: len(counts[b]))
        cons[p] = best
    r["locus_consensus"] = cons.get(a.pos)
    # background: non-consensus base at each column with mapq>=20,bq>=30
    mm_tot = 0
    mm_by_alt = 0
    cols_with_mm = 0
    mm_list = []
    for p, counts in sorted(percol.items()):
        if p == a.pos:
            continue
        c = cons[p]
        for b, obs in counts.items():
            if b != c:
                for mq, bq in obs:
                    if mq >= 20 and bq is not None and bq >= 30:
                        mm_tot += 1
                        if b == alt:
                            mm_by_alt += 1
                            mm_list.append((p, mq, bq))
        if any(b != c for b in counts):
            cols_with_mm += 1
    ncols = len([p for p in percol if p != a.pos])
    r["background"] = dict(
        window_cols=ncols, cols_with_any_mm=cols_with_mm,
        total_mm_mq20_bq30=mm_tot, mm_with_alt_base=mm_by_alt,
        mm_rate_per_col=round(mm_tot / ncols, 4) if ncols else None,
        alt_mm_rate_per_col=round(mm_by_alt / ncols, 4) if ncols else None,
        alt_mm_list=mm_list[:30])

    # alt reads: NM and mismatch offsets within read (vs consensus, rough)
    alts = []
    for col in bam.pileup(a.chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() != alt:
                continue
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            # read-context 5nt around locus in READ orientation
            seq = aln.query_sequence
            ctx = seq[max(0, qpos - 2):qpos + 3].upper()
            alts.append(dict(qname=aln.query_name, nm=nm, mapq=aln.mapping_quality,
                             read_context=ctx, is_rev=aln.is_reverse))
    r["alt_reads_context"] = alts
    r["ref_median_mapq"] = None
    refmqs = []
    for pr_obs in percol.get(a.pos, {}).get(ref, []):
        refmqs.append(pr_obs[0])
    r["ref_read_mapq_observations"] = dict(n=len(refmqs),
                                           median=st.median(refmqs) if refmqs else None)
    report[tag] = r
    bam.close()

with open(a.out, "w") as fh:
    json.dump(report, fh, indent=2, default=str)
print(json.dumps(report, indent=2, default=str))