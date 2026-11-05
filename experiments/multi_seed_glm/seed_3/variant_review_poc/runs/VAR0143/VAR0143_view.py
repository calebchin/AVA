import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
import pysam

pos0 = 121239329 - 1  # 0-based

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=====", name)
    for r in fh.fetch("chr8", pos0-30, pos0+30):
        if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        print(f"start={r.reference_start} strand={'+' if not r.is_reverse else '-'} mapq={r.mapping_quality} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} cig={r.cigarstring[:40]}")
    # consensus context +-10
    fh.reset()
    cols = {}
    for pc in fh.pileup("chr8", pos0-12, pos0+12, truncate=False, stepper="nofilter", min_base_quality=0):
        counts = {}
        for pr in pc.pileups():
            if pr.is_refskip or pr.is_del: continue
            b = pr.alignment.query_sequence[pr.query_position]
            counts[b] = counts.get(b,0)+1
        cols[pc.reference_pos] = counts
    ctx = "".join(max(cols.get(p,{}), key=cols.get(p).get) for p in range(pos0-10, pos0+11))
    print("context (consensus, pos is center):", ctx)
    print("pileup at site:", cols.get(pos0))
