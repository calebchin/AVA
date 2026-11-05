import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_normal
R0 = 4764291
f = open_normal()
outn = []
for read in f.fetch("chr16", R0, R0+1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
        continue
    b, bq = None, None
    for q, r in read.get_aligned_pairs(matches_only=True):
        if r == R0:
            s = read.query_sequence; ql = read.query_qualities
            if s is not None and q < len(s):
                b = s[q].upper(); bq = int(ql[q]) if ql is not None else None
            break
    if b is None:
        continue
    outn.append((read.reference_end, "+" if not read.is_reverse else "-", b, bq, read.reference_start, read.query_alignment_length))
f.close()
from collections import Counter
ends = Counter()
for rend, st, b, bq, rs, qlen in outn:
    ends[(rend, st)] += 1
print("normal reads:", len(outn), "bases:", Counter(b for _,_,b,_,_,_ in outn))
print("normal forward reads ending at rend==4764299:", ends.get((4764299,'+'),0))
for rend_c in sorted(set(r for r,_, in [(e,s) for e,s in ends]))[:50]:
    pass
for (rend, st), c in sorted(ends.items()):
    print("rend=%d strand=%s count=%d" % (rend, st, c))
