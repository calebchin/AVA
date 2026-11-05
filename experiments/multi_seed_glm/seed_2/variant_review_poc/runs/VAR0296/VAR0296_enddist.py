import os, sys, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS1, ALT = "chr1", 89392027, "A"
POS0 = POS1 - 1
handle = bam_access.open_tumor()
ref_ed, alt_ed, rlen = [], [], []
for col in handle.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    for pr in col.pileups:
        aln = pr.alignment; qpos = pr.query_position
        if qpos is None or aln.reference_end is None or aln.reference_start is None: continue
        ed = min(qpos, len(aln.query_sequence) - 1 - qpos)
        rl = aln.reference_end - aln.reference_start
        rlen.append(rl)
        (alt_ed if aln.query_sequence[qpos].upper() == ALT else ref_ed).append(ed)
handle.close()
def summar(v):
    v = sorted(v)
    return dict(n=len(v), mean=round(st.mean(v),1), med=st.median(v),
                lt5=sum(1 for x in v if x<5), lt10=sum(1 for x in v if x<10),
                lt30=sum(1 for x in v if x<30), pct_le30=round(sum(1 for x in v if x<=30)/len(v),3))
print("ref enddist:", summar(ref_ed))
print("alt enddist:", summar(alt_ed))
print("read ref-span length: n=%d min=%d med=%s max=%d" % (len(rlen), min(rlen), st.median(rlen), max(rlen)))
