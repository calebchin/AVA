import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS = "chr12", 11468314
fh = open_tumor()
counts = collections.defaultdict(collections.Counter)
for r in fh.fetch(CHROM, POS-300, POS+300):
    if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    pos = r.get_reference_positions(); seq = r.query_sequence
    for k, p in enumerate(pos): counts[p][seq[k]] += 1
cons = {p: c.most_common(1)[0][0] for p, c in counts.items() if sum(c.values()) >= 20}

mismatch_pos = collections.Counter()
for r in fh.fetch(CHROM, POS-300, POS+300):
    if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    pos = r.get_reference_positions(); seq = r.query_sequence
    try: idx = pos.index(POS)
    except ValueError: continue
    if idx is None or pos[idx] != POS: continue
    base = seq[idx]
    others = [(p, seq[k], r.query_qualities[k]) for k, p in enumerate(pos) if p in cons and seq[k] != cons[p] and p != POS]
    if base == 'T':
        print("ALT %s start=%d nonvar_mism=%s" % (r.query_name, r.reference_start, [(c-POS, b, q) for c, b, q in others]))
        for c, b, q in others: mismatch_pos[(c-POS, b)] += 1
print("ALT nonvar mismatch offset histogram:", dict(mismatch_pos))
