import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr7", 94743745  # 0-based
def scan(handle, label):
    alt_mismatch_pos = collections.Counter()
    ref_mismatch_pos = collections.Counter()
    alt_reads = ref_reads = 0
    for read in handle.fetch(CHROM, POS-60, POS+60):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        refpos = {}
        rp = read.reference_start
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            refpos[rpos] = qpos
        q = refpos.get(POS)
        if q is None:
            continue
        base = seq[q]
        is_alt = (base == "A")
        if is_alt: alt_reads += 1
        else: ref_reads += 1
        # count other mismatches vs reference start... approx: compare bases to consensus by pileup? use simple: other positions where base is not the majority would need consensus; instead tally raw bases per position among alt vs ref reads
        for r, qu in refpos.items():
            if abs(r - POS) > 30: continue
            if r == POS: continue
            b = seq[qu]
            if b in "ACGT":
                (alt_mismatch_pos if is_alt else ref_mismatch_pos)[(r, b)] += 1
    print(label, "alt_reads", alt_reads, "ref_reads", ref_reads)
    return alt_mismatch_pos, ref_mismatch_pos, alt_reads, ref_reads

# Build consensus from ref reads first, then find extra mismatches in alt reads
t, n = open_tumor(), open_normal()
reads = [r for r in t.fetch(CHROM, POS-60, POS+60) if not (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped)]
posbases = collections.defaultdict(collections.Counter)
for read in reads:
    rp = read.reference_start
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if POS-30 <= rpos <= POS+30:
            b = read.query_sequence[qpos]
            if b in "ACGT": posbases[rpos][b] += 1
consensus = {r: c.most_common(1)[0][0] for r, c in posbases.items()}
print("consensus at POS:", consensus.get(POS))

alt_extra = collections.Counter(); ref_extra = collections.Counter()
alt_n = ref_n = 0
for read in reads:
    rp = read.reference_start
    hasalt = False
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == POS and read.query_sequence[qpos] == "A": hasalt = True
    if hasalt: alt_n += 1
    else: ref_n += 1
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if POS-30 <= rpos <= POS+30 and rpos != POS:
            b = read.query_sequence[qpos]
            if b in "ACGT" and b != consensus.get(rpos):
                (alt_extra if hasalt else ref_extra)[rpos] += 1
print("alt_n", alt_n, "ref_n", ref_n)
print("alt extra-mismatch positions (pos:count):", sorted(alt_extra.items()))
print("ref extra-mismatch positions (top):", sorted(ref_extra.items(), key=lambda x:-x[1])[:10])
# normal depth at pos
nn = [r for r in n.fetch(CHROM, POS-2, POS+3) if not (r.is_duplicate or r.is_secondary or r.is_supplementary)]
nb = collections.Counter()
for read in nn:
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == POS: nb[read.query_sequence[qpos]] += 1
print("normal bases at POS:", dict(nb))
