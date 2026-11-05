import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0 = "chr17", 79215474 - 1
bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def base_ctx(bam, offsets, n_reads_wanted=None):
    """base counts at pos0+offset for reads covering pos0"""
    out = {}
    for off in offsets:
        c = {}
        for r in bam.fetch(CHROM, POS0 + min(0, off) - 1, POS0 + max(0, off) + 1):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
            refp = r.get_reference_positions()
            if POS0 not in refp or POS0 + off not in refp: continue
            i = refp.index(POS0 + off)
            b = r.query_sequence[i].upper() if r.query_sequence else None
            c[b] = c.get(b, 0) + 1
        out[off] = c
    return out

print("TUMOR flanking base counts (offset: counts):")
for off, c in base_ctx(bt, [-3, -2, -1, 0, 1, 2, 3]).items():
    print(f"  off={off:+d}: {c}")

print("NORMAL flanking base counts:")
for off, c in base_ctx(bn, [-1, 0, 1]).items():
    print(f"  off={off:+d}: {c}")

# alt-read local mismatch context: for reads supporting alt at pos0, count A's at flanking positions
alt_reads = []
for r in bt.fetch(CHROM, POS0 - 1, POS0):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
    refp = r.get_reference_positions()
    if POS0 not in refp: continue
    if r.query_sequence[refp.index(POS0)].upper() == "A":
        alt_reads.append(r)
print(f"\nalt reads (n={len(alt_reads)}): mismatch flanking context")
for r in alt_reads:
    refp = r.get_reference_positions()
    seq = r.query_sequence
    fl = []
    for off in [-2, -1, 1, 2]:
        p = POS0 + off
        if p in refp:
            fl.append(seq[refp.index(p)].upper())
    print(f"  start={r.reference_start} strand={'+' if not r.is_reverse else '-'} flank(-2:-1,+1:+2)={''.join(fl)}")
