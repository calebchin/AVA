import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 54556869  # 0-based
WIN = 60

def load_reads(fh, name):
    reads = []
    for read in fh.fetch("chr15", POS - WIN, POS + WIN):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        if read.reference_start > POS or read.reference_end <= POS:
            continue
        reads.append(read)
    return reads

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    reads = load_reads(fh, name)
    # consensus base at each window position from REF-supporting reads
    cols = collections.defaultdict(lambda: collections.Counter())
    for read in reads:
        seq = read.query_sequence
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None: continue
            if abs(rp - POS) <= WIN:
                cols[rp][seq[qp].upper()] += 1
    ref_con = {rp: c.most_common(1)[0][0] for rp, c in cols.items() if len(c) >= 3 and c.most_common(1)[0][1] >= 5}
    print("===", name, "reads:", len(reads), "consensus positions:", len(ref_con))
    # non-consensus positions (potential nearby variants)
    extras = []
    for read in reads:
        seq = read.query_sequence
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp not in ref_con: continue
            b = seq[qp].upper()
            if b != ref_con[rp] and abs(rp - POS) > 0:
                extras.append(rp)
    c2 = collections.Counter(extras)
    for rp, n in sorted(c2.items()):
        col = cols[rp]
        print("   pos", rp + 1, "count", n, "col", dict(col))
    # alt reads: mismatches vs consensus
    alts = [r for r in reads if any(seq[qa].upper() == "A" for qa, ra in r.get_aligned_pairs(matches_only=True) if ra == POS)]
    print("   alt reads:", len(alts))
    for r in alts:
        seq = r.query_sequence
        mm = [rp for qp, rp in r.get_aligned_pairs(matches_only=True)
              if rp in ref_con and seq[qp].upper() != ref_con[rp] and rp != POS]
        print("    start", r.reference_start, "strand", "-" if r.is_reverse else "+", "extra_mm_positions", mm)