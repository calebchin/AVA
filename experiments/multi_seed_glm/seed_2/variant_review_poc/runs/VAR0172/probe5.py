import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS1 = "chr20", 54594713
S, E = 54594700, 54594722
bt = bam_access.open_tumor()
cons = {}
for col in bt.pileup(CHROM, S-1, E, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    p = col.reference_pos
    if S-1 > p or p > E-1: continue
    votes = {}
    for pr in col.pileups:
        a, q = pr.alignment, pr.query_position
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or q is None: continue
        votes[(a.query_sequence or "")[q].upper()] = votes.get((a.query_sequence or "")[q].upper(), 0) + 1
    cons[p+1] = max(votes, key=lambda k: votes[k])
cseq = "".join(cons.get(p, "?") for p in range(S, E+1))
print("positions      :", " ".join(str(x%100).rjust(2) for x in range(S, E+1)))
print("CONSENSUS      :", cseq)
mark = "".join("^" if p == POS1 else ("!" if p in (54594710, 54594711) else "'") for p in range(S, E+1))
print("marks          :", mark, "   ^=variant pos  !=co-error positions  '=A-homopolymer")
print()
for col in bt.pileup(CHROM, POS1-1, POS1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS1-1: continue
    for pr in col.pileups:
        a, qpos = pr.alignment, pr.query_position
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or qpos is None: continue
        if (a.query_sequence or "")[qpos].upper() != "A": continue
        pairs = {rp+1: a.query_sequence[q].upper() for q, rp in a.get_aligned_pairs(matches_only=True) if rp is not None and q is not None}
        qs = {rp+1: int(a.query_qualities[q]) for q, rp in a.get_aligned_pairs(matches_only=True) if rp is not None and q is not None and a.query_qualities is not None}
        row = "".join(pairs.get(p, "-") for p in range(S, E+1))
        qrow = ""
        for p in range(S, E+1):
            qrow += (str(qs[p]).rjust(2) if p in qs else "--")
        print(f"{a.query_name[-12:]} seq: {row}")
        print(f"{'':12s} BQ : {qrow}")
bn = bam_access.open_normal()
for col in bn.pileup(CHROM, POS1-1, POS1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS1-1: continue
    for pr in col.pileups:
        a, qpos = pr.alignment, pr.query_position
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or qpos is None: continue
        if (a.query_sequence or "")[qpos].upper() != "A": continue
        pairs = {rp+1: a.query_sequence[q].upper() for q, rp in a.get_aligned_pairs(matches_only=True) if rp is not None and q is not None}
        qs = {rp+1: int(a.query_qualities[q]) for q, rp in a.get_aligned_pairs(matches_only=True) if rp is not None and q is not None and a.query_qualities is not None}
        row = "".join(pairs.get(p, "-") for p in range(S, E+1))
        qrow = ""
        for p in range(S, E+1):
            qrow += (str(qs[p]).rjust(2) if p in qs else "--")
        print(f"N{a.query_name[-12:]} seq: {row}")
        print(f"{'':12s} BQ : {qrow}")
bt.close(); bn.close()
