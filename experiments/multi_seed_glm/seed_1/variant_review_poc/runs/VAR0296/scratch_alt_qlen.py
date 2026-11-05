import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access, math

CHROM, POS0, REF, ALT = "chr1", 89392026, "T", "A"
bam = bam_access.open_tumor()
ref_ed, alt_rows = [], []
for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None: continue
        qlen = aln.query_length or len(aln.query_sequence)
        base = aln.query_sequence[qpos].upper()
        ed = min(qpos, qlen-1-qpos)
        if base == REF: ref_ed.append(ed)
        elif base == ALT: alt_rows.append(dict(qlen=qlen, ed=ed, is_rev=aln.is_reverse))
bam.close()

n5 = sum(1 for d in ref_ed if d <= 5)
print("ref frac<=5:", round(n5/len(ref_ed),4), f"({n5}/{len(ref_ed)})")
n30 = sum(1 for d in ref_ed if d <= 30)
print("ref frac<=30:", round(n30/len(ref_ed),4), f"({n30}/{len(ref_ed)})")
# expected number of alt reads <=30 under the ref end-distance distribution
p30 = n30/len(ref_ed); p5 = n5/len(ref_ed)
a30 = sum(1 for r in alt_rows if r["ed"] <= 30); a5 = sum(1 for r in alt_rows if r["ed"] <= 5)
print("alt <=5:", a5, "binom P(X>=", a5, ")=", round(sum(math.comb(8,k)*p5**k*(1-p5)**(8-k) for k in range(a5,9)),4))
print("alt <=30:", a30, "binom P(X>=", a30, ")=", round(sum(math.comb(8,k)*p30**k*(1-p30)**(8-k) for k in range(a30,9)),6))
print("alt rows:", alt_rows)
# median alt end distance vs ref median
import statistics as st
print("median ed: ref", st.median(ref_ed), "alt", st.median([r["ed"] for r in alt_rows]))
