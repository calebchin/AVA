import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, alt = "chr7", 130174400, "A"
p0 = pos - 1
f = open_tumor()
alts = []
for r in f.fetch(chrom, p0, pos):
    if r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    seq = r.query_sequence
    off = None
    for qp, rp in r.get_aligned_pairs(matches_only=False):
        if rp == p0:
            off = qp
    if off is not None and seq and seq[off] == alt:
        alts.append(r)

print(f"alt fragments found: {len(alts)}")
for r in alts:
    mate = False
    try:
        m = f.mate(r)
        if not m.is_unmapped and not m.is_secondary and not m.is_supplementary:
            if m.reference_start <= p0 < m.reference_end:
                moff = None
                for qp, rp in m.get_aligned_pairs(matches_only=False):
                    if rp == p0:
                        moff = qp
                if moff is not None:
                    mb = m.query_sequence[moff]
                    mate = mb
    except ValueError:
        mate = "no-mate-ref"
    print(f"key={r.query_name} rev={r.is_reverse} tlen={r.template_length} start={r.reference_start} mateCovers={mate is not False} mateBase={mate}")
