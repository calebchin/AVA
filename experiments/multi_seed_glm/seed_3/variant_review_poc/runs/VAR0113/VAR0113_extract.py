import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 44942471, "G", "A"
pos0 = POS - 1

def qpos_of(r, pos0):
    """1-based position in read sequence for reference pos0, via cigar."""
    rp = r.reference_start
    qi = 0
    for (op, ln) in r.cigartuples or []:
        if op in (0, 7, 8):  # M, =, X
            if rp <= pos0 < rp + ln:
                return qi + (pos0 - rp)
            rp += ln; qi += ln
        elif op in (2, 3):  # D, N
            rp += ln
        elif op in (1, 4):  # I, S
            qi += ln
    return None

tf = open_tumor()
print("== TUMOR alt reads: base@pos per read + mate info ==")
for r in tf.fetch(CHROM, pos0, pos0 + 1):
    qi = qpos_of(r, pos0)
    if qi is None:
        continue
    base = r.query_sequence[qi] if r.query_sequence and qi < len(r.query_sequence) else "?"
    if base != ALT:
        continue
    bq = r.query_qualities[qi] if r.query_qualities else None
    print(f"read={r.query_name} start={r.reference_start+1} end={r.reference_end} strand={'+' if not r.is_reverse else '-'}"
          f" mate={r.next_reference_name}:{r.next_reference_start+1} mate_strand={'-' if r.mate_is_reverse else '+'}"
          f" tlen={r.template_length} flag={r.flag} bq={bq}")
    # count mismatches within 10bp of the alt position on this read
    seq = r.query_sequence; qual = r.query_qualities
    # reference around locus: count alt-ish A and ref G seen across this read's aligned span
    mism = []
    rp = r.reference_start; qi2 = 0
    for (op, ln) in r.cigartuples or []:
        if op in (0, 7, 8):
            for k in range(ln):
                rsite = rp + k
                if pos0 - 10 <= rsite <= pos0 + 10 and qi2 + k < len(seq):
                    if seq[qi2 + k] != REF and rsite != pos0:
                        mism.append((rsite + 1, seq[qi2 + k]))
            rp += ln; qi2 += ln
        elif op in (2, 3):
            rp += ln
        elif op in (1, 4):
            qi2 += ln
    print("   mismatches within 10bp (excl. site):", mism)

# Fragment overlap check: reads spanning pos from BOTH strands of same fragment
print("\n== TUMOR all reads at locus ==")
for r in tf.fetch(CHROM, pos0, pos0 + 1):
    qi = qpos_of(r, pos0)
    if qi is None:
        continue
    b = r.query_sequence[qi]
    print(f"{r.query_name[:20]:20s} start={r.reference_start+1} {'+' if not r.is_reverse else '-'} base={b} bq={r.query_qualities[qi] if r.query_qualities else '?'} tlen={r.template_length}")

print("\n== NORMAL: any A at pos among 30 reads? ==")
na = 0
for r in open_normal().fetch(CHROM, pos0, pos0 + 1):
    qi = qpos_of(r, pos0)
    if qi is None: continue
    if r.query_sequence[qi] == ALT: na += 1
print("normal alt-A count:", na)
tf.close()