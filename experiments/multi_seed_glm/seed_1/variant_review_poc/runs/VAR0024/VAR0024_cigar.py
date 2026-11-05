import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
POS0 = 132405477 - 1
for name, h in (("tumor", open_tumor()), ("normal", open_normal())):
    for p in h.pileup("chr11", POS0, POS0 + 1, truncate=True, stepper="samtools", min_base_quality=0, max_depth=10000):
        if p.reference_pos != POS0: continue
        cigars = {}
        for r in p.pileups:
            a = r.alignment
            if a.is_unmapped or a.is_duplicate or a.is_secondary or a.is_supplementary: continue
            b = a.query_sequence[r.query_position] if not (r.is_del or r.is_refskip) else "-"
            key = (b, a.cigarstring if len(a.cigarstring) < 60 else a.cigarstring[:30]+"...")
            cigars.setdefault(key, [0,None]); cigars[key][0]+=1; cigars[key][1]=a.query_name
        print(f"== {name}")
        for (b,c), (cnt,qn) in sorted(cigars.items(), key=lambda kv:-kv[1][0]):
            print(f"  base={b} n={cnt} cigar={c} example={qn}")
