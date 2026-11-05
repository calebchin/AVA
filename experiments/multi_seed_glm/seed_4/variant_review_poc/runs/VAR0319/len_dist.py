import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
CHROM="chr7"; POS0=150016449
for nm, op in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = op()
    lens_ref, lens_alt, starts_alt = [], [], collections.Counter()
    fwd_ref_span, rev_ref_span = 0, 0
    for r in bam.fetch(CHROM, POS0-1, POS0+2):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        if not r.query_sequence: continue
        rp = r.get_reference_positions()
        idx=[i for i,p in enumerate(rp) if p==POS0]
        if not idx: continue
        b = r.query_sequence[idx[0]]
        if b=="C" and nm=="TUMOR":
            lens_alt.append(len(r.query_sequence))
        elif b=="A":
            lens_ref.append(len(r.query_sequence))
            if r.is_reverse: rev_ref_span+=1
            else: fwd_ref_span+=1
    bam.close()
    import statistics
    s=sorted(lens_ref)
    print(nm, "REF read len: n=%d min=%d p10=%d med=%d p90=%d max=%d  | len<80 count=%d frac=%.3f" % (
        len(s), s[0], s[len(s)//10], s[len(s)//2], s[9*len(s)//10], s[-1],
        sum(1 for x in s if x<80), sum(1 for x in s if x<80)/len(s)))
    print(nm, "ALT read lens:", sorted(lens_alt))
