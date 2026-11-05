import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0181")
from bam_access import open_tumor, open_normal

CHROM, POS, IDX = "chr13", 45114780, 45114779

def dump(label, opener):
    print("===", label)
    for r in opener().fetch(CHROM, IDX, IDX + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = list(r.query_qualities)
        left = r.reference_start
        # find query offset of variant
        off = None
        for qp, rp in r.get_aligned_pairs():
            if rp == IDX:
                off = qp
                break
        b = seq[off] if off is not None else "?"
        lb = (min(9, off) + 1) if off is not None else 0
        tail10 = seq[max(0, off - 9):off + 1]
        tailq = [qual[max(0, off - 9):off + 1][-1]]
        print(f"start={left} len={r.infer_query_length()} strand={'-' if r.is_reverse else '+'} "
              f"base={b} off={off}/{len(seq)} enddist={len(seq)-1-off if off is not None else '?'} "
              f"MQ={r.mapping_quality} BQ={qual[off] if off is not None else '?'} NM={r.get_tag('NM')} "
              f"MD={r.get_tag('MD') if r.has_tag('MD') else '-' } dup={r.is_duplicate} supp={r.is_supplementary}")
        print(f"   seq[-20 to variant]: {seq[max(0, off-19):off+1]}")
        print(f"   MD tag: {r.get_tag('MD') if r.has_tag('MD') else 'n/a'}, AS={r.get_tag('AS') if r.has_tag('AS') else 'n/a'}")

dump("TUMOR-all-at-site", open_tumor)
print()
dump("NORMAL-all-at-site", open_normal)