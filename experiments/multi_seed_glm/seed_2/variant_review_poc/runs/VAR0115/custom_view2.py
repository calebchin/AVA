#!/usr/bin/env python
"""Deeper views: MQ-discordance stats, consensus-based flanking mismatch burden,
mate/tag inspection for alt reads at chr19:55767455 T>A. Reads via bam_access only."""
import os, sys, json, collections
import math

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
from scipy.stats import fisher_exact

CHROM, POS1, REF, ALT = "chr19", 55767455, "T", "A"
POS0 = POS1 - 1
W = 40

out = {}


def collect(bam):
    cols = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        cols[col.reference_pos] = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            cols[col.reference_pos].append(
                (aln.query_name, aln.reference_start, int(aln.mapping_quality),
                 bool(aln.is_reverse), aln.query_sequence[pr.query_position].upper(),
                 pr.alignment.query_qualities[pr.query_position] if aln.query_qualities else None))
    return cols


def consensus(cols):
    cons = {}
    for p, reads in cols.items():
        tops = collections.Counter(b for _, _, _, _, b, _ in reads if b)
        if tops:
            base, n = tops.most_common(1)[0]
            if n >= 5 and n / max(1, sum(tops.values())) >= 0.8:
                cons[p] = base
    return cons


for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    cons = consensus(collect(bam))
    alt_rows, ref_rows = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            # consensus-based flanking mismatch count (excluding variant column)
            mm = 0
            for p, cbase in cons.items():
                if p == POS0:
                    continue
                # map read position for reference pos p
                for qp, rp in aln.get_aligned_pairs(matches_only=True):
                    if rp == p and aln.query_sequence[qp].upper() != cbase:
                        mm += 1
            row = dict(qname=aln.query_name, base=base, mapq=int(aln.mapping_quality),
                       rev=bool(aln.is_reverse), start=int(aln.reference_start), flank_mm_vs_consensus=mm,
                       mate_ref=aln.next_reference_name, sa=int(aln.get_tag("SA").count(";")) if aln.has_tag("SA") else 0)
            (alt_rows if base == ALT else ref_rows).append(row)
    bam.close()
    out[label] = dict(cons_window=len(cons), alt=alt_rows,
                      ref_flank_mm_mean=round(sum(r["flank_mm_vs_consensus"] for r in ref_rows) / len(ref_rows), 3) if ref_rows else None,
                      ref_flank_mm_max=max(r["flank_mm_vs_consensus"] for r in ref_rows) if ref_rows else None,
                      alt_flank_mm_mean=round(sum(r["flank_mm_vs_consensus"] for r in alt_rows), 3) if alt_rows else None,
                      alt_flank_mm_max=max(r["flank_mm_vs_consensus"] for r in alt_rows) if alt_rows else None,
                      alt_mate_refs=collections.Counter(r["mate_ref"] for r in alt_rows),
                      alt_sa_counts=[r["sa"] for r in alt_rows])

# MQ-discordance test in TUMOR: P(alt reads all in low-MQ class)
t_alt, t_ref = out["tumor"]["alt"], None
bam = bam_access.open_tumor()
low_thr = 27
t_ref_low = sum(1 for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                                        max_depth=1_000_000, min_base_quality=0) if col.reference_pos == POS0
                for pr in col.pileups
                if not (pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_duplicate or pr.alignment.is_qcfail)
                and pr.query_position is not None and pr.alignment.query_sequence is not None
                and pr.alignment.query_sequence[pr.query_position].upper() == REF
                and pr.alignment.mapping_quality <= low_thr)
bam.close()
out["tumor_ref_lowMQ_count"] = t_ref_low
# Fisher: alt vs ref, low-MQ vs high-MQ, tumor
t_alt_low = sum(1 for r in out["tumor"]["alt"] if r["mapq"] <= low_thr)
n_alt = len(out["tumor"]["alt"]); n_ref = 60
_, p_mq = fisher_exact([[t_alt_low, n_alt - t_alt_low], [t_ref_low, n_ref - t_ref_low]])
out["mq_fisher_tumor"] = dict(alt_low=t_alt_low, alt=n_alt, ref_low=t_ref_low, ref=n_ref, p=round(float(p_mq), 6))

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0115/custom_view2.json", "w"), indent=2, default=lambda o: dict(o))
for label in ("tumor", "normal"):
    o = out[label]
    print(f"== {label}: refFlankMM mean/max={o['ref_flank_mm_mean']}/{o['ref_flank_mm_max']}  altFlankMM mean/max={o['alt_flank_mm_mean']}/{o['alt_flank_mm_max']} consCols={o['cons_window']}")
    print("   alt mate_refs:", dict(o["alt_mate_refs"]), " SA:", o["alt_sa_counts"])
    for r in o["alt"]:
        print(f"   {r['qname']} base={r['base']} MQ={r['mapq']} rev={r['rev']} start={r['start']} flankMM={r['flank_mm_vs_consensus']} mate={r['mate_ref']} SA={r['sa']}")
print("MQ fisher (tumor, <=27 vs >27):", out["mq_fisher_tumor"], " ref_lowMQ:", out["tumor_ref_lowMQ_count"])