import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos = "chr11", 1873867
locus0 = pos - 1

fh = open_tumor()
# Reference context 1873850-1873900
ref_seq = fh.fetch(chrom, locus0 - 20, locus0 + 20)
print("REF context 1873847-1884886-ish (40bp around locus):")
print("  ref[-20..-1]:", ref_seq[:locus0 - (locus0-20)].decode() if isinstance(ref_seq, bytes) else ref_seq[:20])
try:
    ref_txt = ref_seq if isinstance(ref_seq, str) else ref_seq.decode()
    print("ref:", ref_txt)
    # find locus offset
    print("locus base (should be A):", ref_txt[20])
    print("next 10 after locus:", ref_txt[21:31])
except Exception as e:
    print("ref fetch err", e)

print()
print("=== reads whose START is within 1873860-1873880 (tumor), first 12 aligned bases ===")
allreads = []
for r in fh.fetch(chrom, locus0 - 5, locus0 + 5):
    if r.is_unmapped:
        continue
    rpos = r.get_reference_positions(full_length=True)
    if rpos is None or locus0 not in set(rpos):
        continue
    seq = r.query_sequence
    quals = list(r.query_qualities) if r.query_qualities is not None else []
    b_idx = rpos.index(locus0)
    base = seq[b_idx]
    # capture first 12 aligned bases and the reference bases they map to
    first12 = seq[b_idx:b_idx + 12]
    first12_ref = "".join(rpos[b_idx + i] and "-" or "-" for i in range(0))  # unused
    refpos12 = rpos[b_idx:b_idx + 12]
    ref_str = ""
    for p in refpos12:
        ref_str += "?"
    print("start=%d end=%d flag=%d base@locus=%s bq=%d first12=%s ref12pos=%s..%s" % (
        r.reference_start, r.reference_start + r.reference_length, r.flag,
        base, quals[b_idx] if b_idx < len(quals) else -1,
        first12, refpos12[0], refpos12[-1]))

print()
print("=== per-read: does read's base at locus + neighbors match ref? (tumor, all reads) ===")
print("refbase at locus = %s ; expected neighbors from ref context printed above" % ref_txt[20])

# Check read 1bp-shift hypothesis: for the 4 alt reads, compare their
# sequence 1..12 against ref sequence at 1873867.. and at 1873868.. to see
# if an indel/offset explains the G.
alt_starts = []
for r in fh.fetch(chrom, locus0, locus0 + 1):
    rpos = r.get_reference_positions(full_length=True)
    if rpos is None:
        continue
    seq = r.query_sequence
    b_idx = rpos.index(locus0)
    if seq[b_idx] != "G":
        continue
    ref_fwd = ref_txt
    # aligned ref bases for read bases 0..11
    refpos12 = rpos[b_idx:b_idx + 12]
    read12 = seq[b_idx:b_idx + 12]
    # fetch actual reference sequence covering these positions
    basep, lastp = refpos12[0], refpos12[-1]
    refseg = fh.fetch(chrom, basep, lastp + 1)
    if isinstance(refseg, bytes):
        refseg = refseg.decode()
    print("ALT read start=%d flag=%d read12=%s refseg(%d..%d)=%s" % (
        r.reference_start, r.flag, read12, basep + 1, lastp + 1, refseg))
    print("   refpos12:", [p + 1 for p in refpos12])