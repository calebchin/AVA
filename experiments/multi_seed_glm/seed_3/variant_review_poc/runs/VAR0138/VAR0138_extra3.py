import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22253328, "C", "A"
pos0 = POS - 1
LO, HI = pos0 - 120, pos0 + 120

def base_count(fh):
    counts = collections.defaultdict(collections.Counter)
    for r in fh.fetch(CHROM, LO, HI):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if not r.query_sequence:
            continue
        for qp, rp in r.get_aligned_pairs():
            if rp is None or qp is None:
                continue
            if LO <= rp < HI:
                counts[rp][r.query_sequence[qp]] += 1
    return counts

for name in ("TUMOR", "NORMAL"):
    fh = open_tumor() if name == "TUMOR" else open_normal()
    counts = base_count(fh)
    consensus = {p: c.most_common(1)[0][0] for p, c in counts.items() if p != pos0}
    print(f"== {name} == (consensus ref across ±120bp; alt position excluded)")
    per_alt = []
    mismatch_at = collections.defaultdict(list)
    for r in fh.fetch(CHROM, LO, HI):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        if not r.query_sequence:
            continue
        pairs = dict((rp, qp) for qp, rp in r.get_aligned_pairs() if rp is not None and qp is not None)
        if pos0 not in pairs or r.query_sequence[pairs[pos0]] != ALT:
            continue
        extra = [f"{rp-pos0:+d}:{r.query_sequence[pairs[rp]]}(bq={r.query_qualities[pairs[rp]]})"
                 for rp in sorted(pairs) if rp in consensus and rp != pos0 and r.query_sequence[pairs[rp]] != consensus[rp]]
        per_alt.append((r.reference_start, extra))
    n_extra = [len(e) for _, e in per_alt]
    print(f"  alt reads={len(per_alt)} extra-mismatch counts={sorted(n_extra)}")
    for s, e in per_alt:
        print(f"    start={s} extra={e}")
    for rp, bases in sorted(collections.Counter(
            [b.split(':')[1].split('(')[0] for _, es in per_alt for b in es]).items()):
        pass
    shared = collections.Counter([b.split(':')[0] for _, es in per_alt for b in es])
    print(f"  extra-mismatch offsets: {shared.most_common(8)}")