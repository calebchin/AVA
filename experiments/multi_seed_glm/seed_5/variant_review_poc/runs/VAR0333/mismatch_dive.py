"""VAR0333: mismatch signatures of alt reads, ref read-length stats, normal alt reads."""
import sys, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 84553147, "G", "T"
POS0 = POS - 1

def mismatch_blocks(read, idx):
    """List mismatches of this read vs reference at aligned positions."""
    rp = read.get_reference_positions(full_length=True)
    seq = read.query_sequence; qual = read.query_qualities
    out = []
    for qp, p in enumerate(rp):
        if p is None:
            continue
        if seq[qp] in "N":
            continue
        if p == POS0:
            out.append((p, f"{REF}>{seq[qp]}", int(qual[qp]), qp))
            continue
        # we only know ref G here; use the MD tag if available
    md = read.get_tag("MD") if read.has_tag("MD") else None
    return out, md

t = open_tumor()
print("== TUMOR alt read full detail ==")
for read in t.fetch(CHROM, POS0-1, POS):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    rp = read.get_reference_positions(full_length=False)
    if POS0 not in rp: continue
    i = rp.index(POS0)
    if read.query_sequence[i] != ALT: continue
    mism, md = mismatch_blocks(read, i)
    # count mismatches from MD tag
    nm_val = read.get_tag("NM")
    print(f"read {read.query_name[:30]} len={read.query_length} cig={read.cigarstring} MD={md} NM={nm_val}")
    print(f"   seq at site idx {i}: {read.query_sequence[max(0,i-8):i+9]} qualctx {list(read.query_qualities[max(0,i-8):i+9])}")

print("\n== TUMOR ref read length distribution (sample) ==")
lens = collections.Counter()
for read in t.fetch(CHROM, POS0-120, POS+120):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    rp = read.get_reference_positions(full_length=False)
    if POS0 in rp and read.query_sequence[rp.index(POS0)] == REF:
        lens[read.query_length] += 1
print(sorted(lens.items()))

print("\n== NORMAL details ==")
n = open_normal()
for read in n.fetch(CHROM, POS0-1, POS):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate: continue
    rp = read.get_reference_positions(full_length=False)
    if POS0 not in rp: continue
    i = rp.index(POS0)
    if read.query_sequence[i] == ALT:
        md = read.get_tag("MD") if read.has_tag("MD") else None
        print(f"read {read.query_name[:30]} len={read.query_length} cig={read.cigarstring} MD={md} NM={read.get_tag('NM')} bq={read.query_qualities[i]} d3={read.query_length-1-i}")
    elif read.query_sequence[i] == REF and read.query_qualities[i] < 15:
        print(f"low-BQ ref read BQ={read.query_qualities[i]} base={read.query_sequence[i]}")
n.close(); t.close()