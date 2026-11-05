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
    print(f"==== {label} REF reads: full-read mismatch profiles ====")
    tally=collections.Counter()
    n_reads=0
    for col in bam.pileup(CHROM,POS0,POS0+1,truncate=True,stepper="nofilter",max_depth=1_000_000,min_base_quality=0,ignore_overlaps=False):
        if col.reference_pos!=POS0: continue
        for pr in col.pileups:
            aln=pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
            qpos=pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            qb=aln.query_sequence[qpos].upper()
            if qb!=REF: continue
            n_reads+=1
            mm=mm_full(aln)
            for d,b,c,q in mm:
                if d==0: continue
                tally[(d,b,c,q>=25)]+=1
    print(f"  {n_reads} ref reads; extra-mismatch tally (relpos,read>bases,highBQ):")
    for k,v in sorted(tally.items()):
        print(f"    {k}:{v}")
    bam.close()
