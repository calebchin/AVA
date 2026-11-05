import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

CHROM, POS = "chr10", 131853140  # 0-based
POS1 = POS + 1

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    base_mismatch = collections.Counter()
    indels = collections.Counter()
    reads = []
    for r in fh.fetch(CHROM, POS - 60, POS + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        pos = r.reference_start
        idx = POS - pos
        if 0 <= idx < len(seq):
            b = seq[idx]
            if b != "G" and b != "N":
                q = qual[idx] if qual and idx < len(qual) else -1
                base_mismatch[b.upper()] += 1
        # indels overlapping pos
        for refpos, op, oplen in r.get_aligned_pairs(with_seq=False) and []:  # unused
            pass
        # simple indel scan via cigar at reference pos
        # use get_aligned_pairs with matches to find gaps near POS
        pairs = r.get_aligned_pairs()
        for (qpos, rpos) in pairs:
            if rpos is not None and abs(rpos - POS1) <= 5 and (qpos is None):
                indels["indel@near_pos"] += 1
        # neighbors with non-ref mismatches within +/- 5 bp on alt-carrying reads
        nm_pos = []
        mpos = {}
        for (qpos, rpos) in pairs:
            if qpos is None or rpos is None:
                continue
            if qpos < len(seq):
                mpos[rpos] = seq[qpos].upper()
        for rp, b in mpos.items():
            if abs(rp - POS1) <= 5 and b != "N":
                nm_pos.append((rp - POS1, b))
        reads.append(nm_pos)
    # aggregate neighbor mismatch pattern
    nb = collections.Counter()
    for lst in reads:
        for d, b in lst:
            nb[(d, b)] += 1
    print(name, "non-G within +/-5bp (ref window):", dict(sorted(nb.items())))
    del fh

# alt-read extra details: mate start distances, homopolymer context via ref pileup seq
fh = open_tumor()
ctx = {}
for r in fh.fetch(CHROM, POS - 10, POS + 10):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    if r.reference_start <= POS < r.reference_end:
        break  # need reference sequence
print("(context seq requires ref file; skipped)")

# position index of alt base within read (which end)
fh = open_tumor()
for r in fh.fetch(CHROM, POS, POS + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence.upper()
    idx = POS - r.reference_start
    if 0 <= idx < len(seq) and seq[idx] == "T":
        print("alt read: readlen=%d alt_idx=%d frac_along=%.2f strand=%s" %
              (len(seq), idx, idx / len(seq), "+" if not r.is_reverse else "-"))
fh.close()