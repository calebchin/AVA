"""VAR0222 follow-up: CIGAR / aligned-pair level view of the window
chr1:183067814-183067834 to test whether the G>T calls are misaligned
1bp-indel homopolymer artifacts. Also compares per-read alignment over the
'GG' doublet and T-homopolymer.
"""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM = "chr1"
LO, HI = 183067810, 183067840   # 1-based inclusive window
ALT_AT = 183067824

def aligned_pairs(read, lo, hi):
    return [(rp, read.query_sequence[qp], read.query_qualities[qp])
            for qp, rp in read.get_aligned_pairs(matches_only=True) if lo <= rp <= hi]

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    print("=" * 30, name)
    rows = []
    for read in bam.fetch(CHROM, LO - 1, HI):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        pairs = aligned_pairs(read, LO, HI)
        seq = "".join(b for _, b, _ in pairs)
        bqs = list(q for _, _, q in pairs)
        alt_here = any(b == "T" and rp == ALT_AT for rp, b, _ in pairs)
        del_here = any(rp == ALT_AT for rp, b, _ in pairs)
        rows.append((read, seq, bqs, alt_here, pairs))
    # reference consensus from non-alt, high-bq reads
    cnt = {}
    for read, seq, bqs, alt_here, pairs in rows:
        if alt_here:
            continue
        for rp, b, q in pairs:
            if q >= 25:
                cnt.setdefault(rp, {})
                cnt[rp][b] = cnt[rp].get(b, 0) + 1
    print("consensus (1-based pos: base(count), BQ>=25, ref reads only):")
    print(" ".join(f"{rp}:{max(cnt[rp], key=cnt[rp].get)}({cnt[rp][max(cnt[rp], key=cnt[rp].get)]})"
                  for rp in sorted(cnt)))
    print("\nALT-carrying reads (with cigar, dup flag):")
    for read, seq, bqs, alt_here, pairs in rows:
        if not alt_here:
            continue
        print(f"  {read.query_name} strand={'-' if read.is_reverse else '+'} mq={read.mapping_quality} "
              f"start={read.reference_start + 1} dup={read.is_duplicate} cigar={read.cigarstring}")
        print(f"    windowseq(1base {LO}): {seq}")
        print(f"    windowbq:            {bqs}")
        other_mismatch = [(rp, b, q) for rp, b, q in pairs
                          if rp != ALT_AT and rp in cnt and q >= 25 and b != max(cnt[rp], key=cnt[rp].get)]
        if other_mismatch:
            print(f"    OTHER mismatches vs consensus in window: {[(rp, b, q, max(cnt[rp], key=cnt[rp].get)) for rp, b, q in other_mismatch]}")
    print("\ndeletion evidence: reads with a deletion (D) cigar op overlapping window or no aligned base at 824/825:")
    for read, seq, bqs, alt_here, pairs in rows:
        cig = read.cigartuples
        d = [op for op, ln in cig if op == 2]
        if d:
            print(f"  {read.query_name} cigar={read.cigarstring} delLen={d} "
                  f"{'ALT-READ' if alt_here else ''}")
    bam.close()