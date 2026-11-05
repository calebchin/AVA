#!/usr/bin/env python
"""Custom context view for VAR0291 chr6:64138235 G>A.
Per-read neighborhood sequence+quality around the locus for tumor alt and ref
reads, plus a small flanking window pileup to check for correlated noise.
Read-only; run with -I."""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr6", 64138235, "G", "A"
POS0 = POS1 - 1
FLANK = 12

def pileup(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            rows.append(pr)
    return rows

def window_seq(aln, qpos):
    seq = aln.query_sequence
    qual = aln.query_qualities
    lo, hi = max(0, qpos - FLANK), min(len(seq), qpos + FLANK + 1)
    ctx = seq[lo:hi]
    if aln.is_reverse:
        ctx = ctx[::-1]
        quals = qual[lo:hi][::-1]
    else:
        quals = qual[lo:hi]
    # quality trough: count of bases with q<20 in the whole read near qpos
    nearq = [int(q) for q in qual[max(0, qpos-10):qpos+11]]
    return ctx, [int(q) for q in quals], min(nearq) if nearq else None

def view(name):
    bam = bam_access.open_tumor() if name == "tumor" else bam_access.open_normal()
    print(f"=== {name} ===")
    alt_rows, ref_rows, oth_rows = [], [], []
    for pr in pileup(bam):
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        rec = dict(qname=aln.query_name, strand="-" if aln.is_reverse else "+",
                   mapq=int(aln.mapping_quality), bq=bq, qpos=qpos,
                   rd_len=len(aln.query_sequence),
                   start=int(aln.reference_start), end=int(aln.reference_end),
                   nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                   cigar=aln.cigarstring,
                   dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary)
        if base == ALT:
            ctx, quals, nearmin = window_seq(aln, qpos)
            rec["ctx"] = ctx; rec["ctx_bq"] = quals; rec["near_bq_min"] = nearmin
            alt_rows.append(rec)
        elif base == REF:
            rec["ctx_bq_trough"] = None
            q = aln.query_qualities
            rec["low_bq_count"] = sum(1 for x in q if x < 20)
            ref_rows.append(rec)
        else:
            oth_rows.append(rec)
    print(f"alt reads ({len(alt_rows)}):")
    for r in alt_rows:
        print(json.dumps(r))
    print(f"ref low-BQ read distribution (reads with >=1 base Q<20): "
          f"{sum(1 for r in ref_rows if r['low_bq_count'] > 0)}/{len(ref_rows)}")
    lows = sorted((r["low_bq_count"] for r in ref_rows if r["low_bq_count"] > 0), reverse=True)
    print(f"low-BQ base counts per such read (top): {lows[:15]}")
    print(f"other-base reads: {len(oth_rows)}")
    for r in oth_rows[:10]:
        print(json.dumps(r))
    bam.close()

view("tumor")
view("normal")

# flanking window: any alt-supporting noise nearby in tumor (context artifact check)
bt = bam_access.open_tumor()
print("=== tumor flanking window ±25bp base composition (non-ref fraction) ===")
for p in range(POS0 - 25, POS0 + 26):
    counts = {}
    for col in bt.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qt = pr.query_position
            if qt is None or a.query_sequence is None:
                continue
            b = a.query_sequence[qt].upper()
            counts[b] = counts.get(b, 0) + 1
    tot = sum(counts.values())
    if tot:
        nonref = tot - counts.get("G", 0)  # placeholder, recomputed below
    print(p + 1, counts)
bt.close()