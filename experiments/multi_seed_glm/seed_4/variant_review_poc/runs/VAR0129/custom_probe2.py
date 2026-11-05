#!/usr/bin/env python
"""Follow-up probe: inspect local sequence of alt reads and per-column
non-ref base counts at nearby positions (is the shared mismatch pattern
a real haplotype or read-specific error?)."""
import os, sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr1", 57432684
POS0 = POS1 - 1
WIN = 25  # extend window +/-25bp

bam = bam_access.open_tumor()

# per-column stats over a wider window
cols = {}
for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                      stepper="nofilter", max_depth=100000, min_base_quality=0,
                      ignore_overlaps=False):
    p = col.reference_pos
    c = collections.Counter()
    bqs = []
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
        q = pr.query_position
        if q is None or a.query_sequence is None: continue
        b = a.query_sequence[q].upper()
        bq = a.query_qualities[q] if a.query_qualities is not None else 0
        c[b] += 1
        if b != "C" + "" :  # just count
            pass
        bqs.append((b, int(bq)))
    cols[p] = c

print(f"pos {'consensus':12} {'counts':30} {'nonC_frac':9}")
for p in range(POS0 - WIN, POS0 + WIN + 1):
    c = cols.get(p, {})
    tot = sum(c.values())
    if tot == 0: continue
    cons = c.most_common(1)[0][0]
    nonc = tot - c.get(cons, 0)
    print(f"{p+1:11d} {cons:12} {dict(c)!s:30} {nonc/tot:9.3f}")

# actual read sequence around the variant for the 4 alt reads (and check if
# they really look like misalignments or read-specific damage)
target_names = {
 "K00139:315:HKKFGBBXX:7:1127:14702:26614",
 "K00139:315:HKKFGBBXX:3:1225:7567:48221",
 "K00139:315:HKKFGBBXX:1:1101:17686:11144",
 "K00139:315:HKKFGBBXX:7:2226:8176:27898",
}
print("\n--- alt read sequences around variant (read coords) ---")
for aln in bam.fetch(CHROM, POS0 - 60, POS0 + 60):
    if aln.query_name not in target_names or aln.is_secondary or aln.is_supplementary:
        continue
    qpos_at_site = None
    # recompute query pos for POS0
    rp = aln.reference_start; qp = 0
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):
            if rp <= POS0 < rp + ln:
                qpos_at_site = qp + (POS0 - rp)
            rp += ln; qp += ln
        elif op == 1:
            qp += ln
        elif op in (2, 3):
            rp += ln
        elif op == 4:
            qp += ln
        elif op == 6:
            pass
    if qpos_at_site is None: continue
    seg = aln.query_sequence[max(0, qpos_at_site-12): qpos_at_site+13]
    bqs = aln.query_qualities[max(0, qpos_at_site-12): qpos_at_site+13] if aln.query_qualities else None
    print(aln.query_name, "centered (alt=C>T):", seg, "BQ:", list(bqs) if bqs is not None else None,
          "marker:variant" if seg[12]=='T' else "marker:?")
    # also mark which of the other two haplotype-mismatch (86,89,91) fall here
    ref = aln.reference_start; qp = 0
    other = {}
    for op, ln in (aln.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(ln):
                pp = ref + i
                if pp in (57432685, 57432688, 57432690, 57432692):
                    other[pp+1] = aln.query_sequence[qp+i].upper()
                qp += 1
            ref += ln
        elif op == 1: qp += ln
        elif op in (2,3): ref += ln
        elif op == 4: qp += ln
    print("   bases at 57432686/89/91/93:", {str(k): v for k, v in sorted(other.items())})

# ref-read base qualities near the same positions: what's the baseline BQ at this site?
print("\n--- all reads: base + BQ at ref positions 86/89/91 ---")
site_reads = collections.defaultdict(list)
for aln in bam.fetch(CHROM, POS0, POS0+1):
    pass
for p_test in (POS0, 57432685, 57432686 + 0, 57432688, 57432690, 57432692 - 1):
    pass
for p_test_col, p_label in ((POS0, "57432684(var)"), (POS0+2, "57432686"), (POS0+5, "57432689"), (POS0+7, "57432691")):
    vals = collections.Counter()
    for col in bam.pileup(CHROM, p_test_col, p_test_col+1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p_test_col: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            q = pr.query_position
            if q is None or a.query_sequence is None: continue
            vals[(a.query_sequence[q].upper(), int(a.query_qualities[q]))] += 1
    print(p_label, dict(vals))
bam.close()