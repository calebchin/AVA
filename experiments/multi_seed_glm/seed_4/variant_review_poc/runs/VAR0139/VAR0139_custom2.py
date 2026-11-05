import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor

tf = open_tumor()
chrom='chr1'
sites=[151033001,151033016,151033021,151033023,151033026,151033063,151033065]
qname='K00139:315:HKKFGBBXX:7:2206:29501:15890'
# count per-site alt support among all reads overlapping site
for s in sites:
    s0=s-1
    reads=[r for r in tf.fetch(chrom,s0,s0+1) if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]
    supp={'C':0,'T':0,'A':0,'G':0,'other':0}
    for r in reads:
        for q,ref,refb in r.get_aligned_pairs(with_seq=True):
            if q is not None and ref==s0:
                b=r.query_sequence[q]
                supp[b if b in supp else 'other']+=1
                break
    print(s, "depth=",len(reads), "counts:", supp)

# mate of the alt read
alt=[r for r in tf.fetch(chrom, 151030000, 151034000) if r.query_name==qname]
for r in alt:
    print("read:", r.flag, r.reference_start+1, r.reference_end, "mate:", r.next_reference_start+1 if r.next_reference_start else None, "matepos strand:", r.mate_is_reverse)
tf.close()
