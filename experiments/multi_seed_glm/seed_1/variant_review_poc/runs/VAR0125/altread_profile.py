"""Per-read profile of the 5 VAR0125 alt reads: mismatches vs majority consensus
within +/-30bp, full CIGAR, insertion/deletion placement near the locus."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS0 = 155025113

# pass 1: consensus including A/G
def consensus_of(af):
    cols = {}
    for read in af.fetch("chr6", POS0 - 60, POS0 + 61):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.reference_start is None:
            continue
        seq = read.query_sequence
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if POS0 - 60 <= rpos <= POS0 + 60 and qpos is not None and qpos < len(seq):
                cols.setdefault(rpos, []).append(seq[qpos])
    rel = {}
    for rpos, bases in cols.items():
        if len(bases) >= 5:
            rel[rpos - POS0] = max(set(bases), key=bases.count)
    return rel

t = open_tumor()
cons = consensus_of(t)
print("consensus:", {k: cons[k] for k in sorted(cons)})

print("\n=== TUMOR alt reads (T at POS0) ===")
for read in t.fetch("chr6", POS0 - 60, POS0 + 61):
    if read.is_duplicate or read.is_secondary or read.is_supplementary or read.reference_start is None:
        continue
    seq = read.query_sequence
    qmap = {qpos: rpos for rpos, qpos in read.get_aligned_pairs(matches_only=True)}
    if POS0 not in qmap.values() and True:
        p = POS0 - read.reference_start
        if not (0 <= p < len(seq)):
            continue
        if not (0 <= p < len(seq) and read.reference_start <= POS0 < read.reference_end):
            continue
        if seq[p] != "T":
            continue
    mism = []
    dels, ins = [], []
    for qpos, rpos in read.get_aligned_pairs(matches_only=False):
        if rpos is None:
            if len(ins) < 5 and qpos is not None:
                ins.append((qpos + read.reference_start, seq[qpos]))
            continue
        if qpos is None:
            if POS0 - 30 <= rpos <= POS0 + 30:
                dels.append(rpos - POS0)
            continue
        if qpos >= len(seq):
            continue
        refb = cons.get(rpos - POS0)
        b = seq[qpos]
        if refb is not None and b != refb and POS0 - 30 <= rpos <= POS0 + 30:
            mism.append((rpos - POS0, f"{refb}>{b}"))
        elif refb is not None and b != refb:
            mism.append(("far", rpos, f"{refb}>{b}"))
    print(read.query_name, "-" if read.is_reverse else "+", "mq", read.mapping_quality,
          "start", read.reference_start + 1, "cigar", read.cigarstring,
          "dels(-30..30)", dels, "ins", ins)
    print("   mismatches:", mism)
t.close()

print("\n=== NORMAL reads with any T at rel -1 or rel 0 ===")
n = open_normal()
ncons = consensus_of(n)
for read in n.fetch("chr6", POS0 - 10, POS0 + 11):
    if read.is_duplicate or read.is_secondary or read.is_supplementary or read.reference_start is None:
        continue
    seq = read.query_sequence
    qmap = {qpos: rpos for qpos, rpos in []}
    pmap = dict((rpos, qpos) for rpos, qpos in read.get_aligned_pairs(matches_only=True) if qpos is not None)
    for rcheck in (POS0, POS0 - 1):
        if rcheck in pmap:
            qpos = pmap[rcheck]
            if qpos < len(seq) and seq[qpos] == "T" and ncons.get(rcheck - POS0) != "T":
                print("normal T read:", read.query_name, "-" if read.is_reverse else "+",
                      "mq", read.mapping_quality, "bq", read.query_qualities[qpos],
                      "start", read.reference_start + 1, "nm", read.get_tag("NM") if read.has_tag("NM") else "?")
n.close()