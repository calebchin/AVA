#!/usr/bin/env python
"""Secondary-mismatch site characterization for VAR0227."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr14"
POS0 = 21068745 - 1

def pileup_at(bam, pos0):
    counts = collections.Counter()
    bqs = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                counts["skip"] += 1
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            counts[b] += 1
            if b != "N":
                bqs.append((b, bq, aln.is_reverse))
    return counts, bqs

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

# Reference sequence at the two positions, pulled from the tumor handle's reference
refseq = bt.fetch(CHROM, POS0 - 3, POS0 + 6)
print("bam reference seq chr14:21068743-21068750 (7bp, 0-based fetch POS0-3..POS0+5):", refseq)

for pos0 in (POS0, POS0 + 1):
    name = f"chr14:{pos0+1}"
    ct, bqst = pileup_at(bt, pos0)
    cn, bqsn = pileup_at(bn, pos0)
    print(f"TUMOR  {name}: bases={dict(ct)}")
    bq_hist = collections.Counter()
    for b, bq, rev in bqst:
        if b not in ("A", "C", "G", "T"):
            continue
        bq_hist[(b, bq if bq is None else bq // 10 * 10)] += 1
    print(f"   per-base BQ-bucket: {dict(sorted(bq_hist.items()))}")
    print(f"NORMAL {name}: bases={dict(cn)}")

# Where are the 3 ref reads' NM=1 mismatches (outside/inside window)?
def refread_nm_locs(bam):
    res = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qp].upper() == "G":
                nm = aln.get_tag("NM") if aln.has_tag("NM") else None
                if nm and nm >= 1:
                    locs = []
                    try:
                        rs = aln.get_reference_sequence()
                    except Exception:
                        rs = ""
                    for q, r in aln.get_aligned_pairs(matches_only=True):
                        if q is None or r is None:
                            continue
                        if 0 <= r - aln.reference_start < len(rs) and aln.query_sequence[q].upper() != rs[r - aln.reference_start].upper():
                            locs.append(r + 1)
                    res.append((aln.query_name, nm, locs[:5]))
    return res

print("TUMOR ref-read NM>=1 locs:", refread_nm_locs(bt))
print("NORMAL ref-read NM>=1 locs:", refread_nm_locs(bn))

# alt reads: base + BQ at pos 21068746
print("TUMOR alt reads base/BQ at 21068746 and full 5bp local haplotype:")
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        qp = pr.query_position
        if qp is None or aln.query_sequence is None:
            continue
        if aln.query_sequence[qp].upper() != "A":
            continue
        hap = ""
        for q, r in aln.get_aligned_pairs(matches_only=True):
            if r is not None and POS0 - 2 <= r <= POS0 + 2:
                hap += aln.query_sequence[q].upper()
        bq2 = None
        for q, r in aln.get_aligned_pairs(matches_only=True):
            if r == POS0 + 1:
                bq2 = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
        print(f"  {aln.query_name} strand={'-' if aln.is_reverse else '+'} local={hap} bq@+1={bq2}")

bt.close(); bn.close()