import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 105598606  # 1-based
chrom = "chr7"

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    print("====", name, "====")
    for r in fh.fetch(chrom, POS - 1, POS):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        refpos = r.get_reference_positions()
        idx = refpos.index(POS - 1) if (POS - 1) in refpos else None
        if idx is None:
            continue
        base = seq[idx]; bq = qual[idx]
        left = seq[max(0, idx - 8):idx]
        right = seq[idx + 1:idx + 9]
        end_dist = min(idx, len(seq) - 1 - idx)
        print(f"{base} bq={bq} strand={'+' if not r.is_reverse else '-'} mapq={r.mapping_quality} "
              f"enddist={end_dist}(L{idx}/R{len(seq)-1-idx}) nm={r.get_tag('NM') if r.has_tag('NM') else '?'} "
              f"start={r.reference_start} ctx={left}[{base}]{right} clipL={r.cigartuples[0][1] if r.cigartuples[0][0]==4 else 0} "
              f"clipR={r.cigartuples[-1][1] if r.cigartuples[-1][0]==4 else 0} readlen={len(seq)}")
