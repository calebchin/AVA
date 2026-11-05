#!/usr/bin/env python
"""Small custom window view for VAR0226 (chr4:134864065 G>C).

Uses bam_access helper only. Adds:
  - per-alt-read list of mismatch positions relative to locus (are extra NM
    mismatches clustered near the locus -> misalignment signature, or spread out)
  - window pileup (±60bp) counts of non-ref bases per position, tumor vs normal
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM = "chr4"
POS1 = 134864065
POS0 = POS1 - 1
REF, ALT = "G", "C"
W = 60

def mismatch_pos_relative(aln, pos0, lo, hi):
    try:
        pairs = aln.get_aligned_pairs(matches_only=True, with_seq=True)
    except Exception:
        return []
    out = []
    for q, r, s in pairs:
        if r is None or s is None:
            continue
        if r < lo or r > hi:
            continue
        if q is None:
            continue
        seq = aln.query_sequence
        if seq is None:
            continue
        qb = seq[q].upper()
        refb = s.upper()
        if qb != refb:
            out.append((r, r - pos0, qb, refb, int(aln.mapping_quality)))
    return out

def window_counts(bam, label):
    lo, hi = POS0 - W, POS0 + W + 1
    sub_counts = collections.Counter()
    lowbq_sub = 0
    for col in bam.pileup(CHROM, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        refpos = col.reference_pos
        if refpos == POS0 or not (lo <= refpos < hi):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qb = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 0
            # need reference base: use reference sequence via get_aligned_pairs(with_seq)
            pairs = {p[1]: p[2] for p in aln.get_aligned_pairs(matches_only=True, with_seq=True)
                     if p[1] is not None}
            refb = pairs.get(refpos)
            if refb is None:
                continue
            if qb != refb.upper():
                key = (refpos, refb.upper(), qb)
                if bq >= 25:
                    sub_counts[key] += 1
                else:
                    lowbq_sub += 1
    print(f"[{label}] lowBQ substitutions in window: {lowbq_sub}")
    # print positions with >=3 high-BQ mismatches (candidate neighbor variants)
    bypos = collections.defaultdict(collections.Counter)
    for (r, rb, qb), n in sub_counts.items():
        bypos[r][f"{rb}>{qb}"] += n
    rows = []
    for r in sorted(bypos):
        c = bypos[r]
        tot = sum(c.values())
        if tot >= 3:
            top = ",".join(f"{k}:{v}" for k, v in c.most_common())
            rows.append(f"{r-diff_base(rel)}:{top}" )
    print(f"[{label}] positions with >=3 high-BQ mismatches in window ({W}bp each side):")
    for row in rows:
        print("   ", row)
    if not rows:
        print("    (none)")

def rel(p):
    return None

def diff_base(rel0):
    return POS0

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

# per-alt-read mismatch maps in ±60bp
print("== TUMOR alt reads: mismatches within ±60bp of locus (rel_pos in bp; 0 = variant site) ==")
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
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
        qb = aln.query_sequence[qpos].upper()
        if qb != ALT:
            continue
        mm = mismatch_pos_relative(aln, POS0, POS0 - W, POS0 + W)
        desc = "; ".join(f"{d:+d}({b}>{c},mq{m})".replace("+0", "0") if d else f"VARIANT({b}>{c})"
                         for r, d, b, c, m in mm)
        print(f"  mq={aln.mapping_quality} start={aln.reference_start} strand={'-' if aln.is_reverse else '+'} | {desc}")

print()
print("== window substitution landscape ==")
window_counts(bt, "tumor")
window_counts(bn, "normal")
bt.close(); bn.close()