import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
from collections import Counter
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr13", 110954574, "C", "T"
zero = POS - 1

for name, bam in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"== {name} ==")
    seqs = []
    for r in bam.fetch(CHROM, zero, POS + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        positions = r.get_reference_positions(full_length=False)
        if zero in positions:
            idx = positions.index(zero)
            base = r.query_sequence[idx]
            bq = r.query_qualities[idx]
            read_len = r.query_alignment_length
            cycle_from_start = idx + 1
            dist_to_start = idx
            dist_to_end_3p = read_len - 1 - idx if not r.is_reverse else idx
            print(f"{r.query_name:32s} flag={r.flag:5d} len={read_len:3d} base={base} bq={bq:3d} "
                  f"MQ={r.mapping_quality:2d} rev={r.is_reverse} cycleFromStart={cycle_from_start:3d} "
                  f"distLeft={idx:3d} distRight={read_len-1-idx:3d} mateChrMatePos=({r.next_reference_id},{r.next_reference_start}) "
                  f"mateStartsSame={abs(r.next_reference_start - r.reference_start)<10}")
        seqs.append((r.reference_start, r.query_sequence))
    # local sequence context +-10 around the variant from a well-aligned read
    for start, s in seqs[:1]:
        lo = zero - start
        print("context 1-based pos:", POS - start + 1, "in read; context:", s[lo-10:lo], "[", s[lo], "]", s[lo+1:lo+11])
    # reference-context error rate at other positions in a +-5 window (reads from tumor)
    for w in range(POS - 4, POS + 5):
        if w == POS: continue
        c = Counter()
        for r in bam.fetch(CHROM, w - 1, w):
            if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
            positions = r.get_reference_positions()
            if (w - 1) in positions:
                c[r.query_sequence[positions.index(w - 1)]] += 1
        tot = sum(c.values())
        if tot:
            print(f"  window {w}: {dict(c)} (non-ref {tot - c.get('C',0)}/{tot})")