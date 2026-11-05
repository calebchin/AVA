import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
POS0 = 7329171
bam = bam_access.open_tumor()
reads = [a for a in bam.fetch("chr2", POS0, POS0 + 1) if not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)]
print("region reads:", len(reads))
detail = 0
found_base = {}
for a in reads:
    if a.reference_start > POS0 or a.reference_end is None or a.reference_end <= POS0:
        continue
    qpos = None
    for r, q in a.get_aligned_pairs(matches_only=True):
        if r == POS0:
            qpos = q
            break
    if qpos is None:
        continue
    detail += 1
    b = a.query_sequence[qpos].upper()
    found_base[b] = found_base.get(b, 0) + 1
print("detail rows:", detail, "bases:", found_base)
# print one read's aligned pairs around POS0
a = reads[0]
pairs = [p for p in a.get_aligned_pairs(matches_only=True) if POS0 - 3 <= p[0] <= POS0 + 3]
print("first read pairs near pos:", pairs, "ref_start", a.reference_start)