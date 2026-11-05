import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor
import pysam
POS = 4764292  # 1-based
ref_f = open_tumor()
for read in ref_f.fetch("chr16", POS-1, POS):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
        continue
    seq = read.query_sequence
    quals = read.query_qualities
    # reference span
    if read.reference_start >= POS or read.reference_end < POS:
        continue
    # query index of the variant base
    qi = None
    rpos = read.reference_start
    for qpos, r in read.get_aligned_pairs(matches_only=False):
        if r is not None and r == POS-1 and qpos is not None:
            qi = qpos
            break
    if qi is None:
        continue
    ref_base = read.get_forward_sequence()[qi] if False else None
    fseq = seq.upper()
    # forward-strand representation as sequenced
    is_fwd = not read.is_reverse
    base_seq = fseq[qi]
    dist_end = (len(fseq)-1-qi) if is_fwd else qi
    tail = fseq[-12:] if is_fwd else fseq[:12]  # sequenced orientation near read end in ref-forward coords
    tail_q = quals[-12:] if is_fwd else quals[:12]
    print("strand=%s base=%s bq=%d dist_end=%d | ref-fwd-tail=%s tailQ=%s | start=%d cigar=%s" % (
        "+" if is_fwd else "-", base_seq, quals[qi], dist_end, tail, list(map(int, tail_q)),
        read.reference_start, read.cigarstring))
    print("    full_read_ref_fwd:", fseq)
ref_f.close()
