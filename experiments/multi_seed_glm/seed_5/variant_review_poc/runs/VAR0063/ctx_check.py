import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

POS = 1873866
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    ind = collections.Counter(); ins = collections.Counter()
    starts_at_pos = 0
    for r in fh.fetch("chr11", POS-200, POS+100):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        cig = r.cigar
        refp = r.reference_start
        for op, l in cig:
            if op == 2:
                if abs(refp - POS) <= 15: ind[refp] += 1
                refp += l
            elif op == 0 or op == 1:
                if op == 1:
                    if abs(refp - POS) <= 15: ins[refp] += 1
                else:
                    refp += l
        if r.reference_start == POS: starts_at_pos += 1
    print(name, "D near:", dict(ind), "I near:", dict(ins), "reads whose ref_start==variant pos:", starts_at_pos)
