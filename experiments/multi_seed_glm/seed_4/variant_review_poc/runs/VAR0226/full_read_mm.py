import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
CHROM="chr4"; POS0=134864064; REF="G"; ALT="C"
def mm_full(aln):
    out=[]
    for q,r,s in aln.get_aligned_pairs(matches_only=True, with_seq=True):
        if q is None or r is None or s is None: continue
        qb=aln.query_sequence[q].upper()
        if qb!=s.upper():
            bq=aln.query_qualities[q] if aln.query_qualities is not None else 0
            out.append((r-POS0,qb,s.upper(),int(bq)))
    return out
for label,bam_fn in (("tumor",bam_access.open_tumor),("normal",bam_access.open_normal)):
    bam=bam_fn()
    print(f"==== {label}: full-read mismatch maps of all non-dup primary reads at locus ====")
    for col in bam.pileup(CHROM,POS0,POS0+1,truncate=True,stepper="nofilter",max_depth=1_000_000,min_base_quality=0,ignore_overlaps=False):
        if col.reference_pos!=POS0: continue
        for pr in col.pileups:
            aln=pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
            qpos=pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            qb=aln.query_sequence[qpos].upper()
            is_alt = qb==ALT
            mm=mm_full(aln)
            if is_alt:
                hi=[f"{d:+d}({b}>{c},q{q})".replace("+0","0") for d,b,c,q in mm if d!=0 and q>=25]
                lo=[f"{d:+d}({b}>{c},q{q})".replace("+0","0") for d,b,c,q in mm if d!=0 and q<25]
                print(f"  ALT mq={aln.mapping_quality} strand={'R' if aln.is_reverse else 'F'} | highBQ-extra:{hi or '-'} | lowBQ-extra:{lo or '-'}")
    bam.close()
