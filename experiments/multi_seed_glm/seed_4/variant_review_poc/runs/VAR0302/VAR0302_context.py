import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr7"
POS = 140125683  # 1-based
WIN = 60
LO, HI = POS - WIN, POS + WIN  # 1-based inclusive

def window_profile(af, sample):
    counts = collections.defaultdict(collections.Counter)
    for r in af.fetch(CHROM, LO - 1, HI):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail or r.is_unmapped:
            continue
        if r.mapping_quality < 20:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None:
                continue
            p1 = rpos + 1
            if LO <= p1 <= HI:
                base = r.query_sequence[qpos].upper()
                counts[p1][base] += 1
    print(f"=== {sample}: per-position base counts (MAPQ>=20, MQ-window {LO}-{HI}) ===")
    for p1 in sorted(counts):
        c = counts[p1]
        tot = sum(c.values())
        noncons = {b: n for b, n in c.items() if n < tot * 0.5 and b != c.most_common(1)[0][0]}
        main = c.most_common(1)[0]
        flag = " <<<" if p1 == POS else ""
        extras = f"  minor={noncons}" if noncons else ""
        print(f"  pos {p1}: main={main[0]}({main[1]}/{tot}){extras}{flag}")
    return counts

tf, nf = open_tumor(), open_normal()
ct = window_profile(tf, "TUMOR")
cn = window_profile(nf, "NORMAL")

print("\n=== Alt-read mismatch scan (tumor, +/-60bp) ===")
for r in tf.fetch(CHROM, POS - 1, POS):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    base_at = None
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos is not None and rpos + 1 == POS:
            base_at = r.query_sequence[qpos].upper()
    print(f"  read start={r.reference_start+1} strand={'+' if not r.is_reverse else '-'} mq={r.mapping_quality} "
          f"consensus_base_at_POS={base_at}")
    other = collections.Counter()
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos is None or qpos is None: continue
        p1 = rpos + 1
        if LO <= p1 <= HI and p1 != POS:
            if ct.get(p1) and r.query_sequence[qpos].upper() == 'G' and base_at == 'G':
                # count where this read has a base differing from window consensus
                pass
    mism = []
    for qpos, rpos in r.get_aligned_pairs(matches_only=True):
        if rpos is None or qpos is None: continue
        p1 = rpos + 1
        if LO <= p1 <= HI and p1 != POS:
            consensus = ct[p1].most_common(1)[0][0]
            b = r.query_sequence[qpos].upper()
            if b != consensus:
                mism.append((p1, b, consensus))
    print(f"    deviations from window consensus: {mism}")