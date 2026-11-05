import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0165")
from VAR0165_bam_access import open_tumor

POS0 = 31087592 - 1
W = 40
from collections import Counter
fh = open_tumor()
counts = {POS0 + d: Counter() for d in range(-W, W + 1)}
for r in fh.fetch("chr5", POS0 - W, POS0 + W + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped or r.query_sequence is None:
        continue
    seq, qual = r.query_sequence, r.query_qualities
    for i, p in enumerate(r.get_reference_positions(full_length=False)):
        if p in counts:
            counts[p][seq[i]] += 1
print("pos(ref-ish consensus, depth, altfrac): for window")
for p in sorted(counts):
    c = counts[p]
    tot = sum(c.values())
    if tot == 0:
        continue
    top, n = c.most_common(1)[0]
    marks = ""
    if p == POS0:
        marks = "  <-- VARIANT POS (ref A, alt C)"
    print(f"{p + 1}\t{top}\t{c.get('A', 0)}A {c.get('C', 0)}C {c.get('G', 0)}G {c.get('T', 0)}T\tdepth={tot}{marks}")