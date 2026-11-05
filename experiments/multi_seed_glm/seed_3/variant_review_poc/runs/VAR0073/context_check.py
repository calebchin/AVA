import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

def pileup_str(bam, name, start0, end0):
    print(f"--- {name} pileup {start0+1}-{end0} ---")
    for col in bam.pileup("chr15", start0, end0, truncate=False, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        cnt = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            seq = aln.query_sequence or ""
            q = pr.query_position
            b = seq[q].upper() if (q is not None and q < len(seq)) else "*"
            if aln.is_reverse:
                b = b.lower()
            cnt[b] += 1
        print(f"  {col.reference_pos+1}: depth={len(cnt and col.pileups)} {' '.join(f'{k}:{v}' for k,v in cnt.most_common())}")

for lo, hi in [(70449441, 70449451), (70449433, 70449437)]:
    pileup_str(bam_access.open_tumor(), "TUMOR", lo-1, hi)
    pileup_str(bam_access.open_normal(), "NORMAL", lo-1, hi)
