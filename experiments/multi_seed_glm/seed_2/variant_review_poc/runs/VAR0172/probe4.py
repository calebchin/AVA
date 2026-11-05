import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM = "chr20"
POS1 = 54594713
S, E = 54594695, 54594725  # 1-based inclusive
bt = bam_access.open_tumor(); bn = bam_access.open_normal()
def cons_seq(bam, s, e):
    out = {}
    for col in bam.pileup(CHROM, s-1, e, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < s-1 or p > e-1: continue
        votes = {}
        for pr in col.pileups:
            a, q = pr.alignment, pr.query_position
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or q is None: continue
            b = (a.query_sequence or "")[q].upper()
            votes[b] = votes.get(b, 0) + 1
        if votes: out[p] = max(votes, key=lambda k: votes[k])
    return out
ct = cons_seq(bt, S, E)
cn = cons_seq(bn, S, E)
print("consensus ", S, "-", E)
print("TUMOR   :", "".join(ct.get(p, ".") for p in range(S-1, E)))
print("NORMAL  :", "".join(cn.get(p, ".") for p in range(S-1, E)))
lab = "".join("^" if p+1 == 54594713 or p+1 in (54594710, 54594711) else " " for p in range(S-1, E))
print("marks(*variant) :", lab)
print("pos ticks: 54594700 at index", 54594700-S, "54594710 idx", 54594710-S, "54594713 idx", 54594713-S-1)
# alt read aligned sequences in this window
for tag, bam in (("TUMOR", bt), ("NORMAL", bn)):
    for col in bam.pileup(CHROM, POS1-1, POS1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS1-1: continue
        for pr in col.pileups:
            a, qpos = pr.alignment, pr.query_position
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or qpos is None: continue
            if (a.query_sequence or "")[qpos].upper() != "A": continue
            pairs = {rp: a.query_sequence[q].upper() for q, rp in a.get_aligned_pairs(matches_only=True) if q is not None and rp is not None}
            row = "".join(pairs.get(p, "-") for p in range(S-1, E))
            qs = a.query_qualities
            qual = {rp: int(qs[q]) for q, rp in a.get_aligned_pairs(matches_only=True) if q is not None and rp is not None and rp is not None}
            qrow = "".join(str(qual[p]) if p in qual else "-" for p in range(S-1, E) if p in qual)
            print(f"{tag} {a.query_name[-15:]} row({S}-{E}): {row}")
            print(f"{tag} {'':15s} qual:        {qrow}")
bt.close(); bn.close()
