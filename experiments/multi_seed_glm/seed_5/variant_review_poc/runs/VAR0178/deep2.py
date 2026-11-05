import sys, pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
POS0 = 18745243
# Build consensus from tumor pileup across window
bt = bam_access.open_tumor()
consensus = {}
for col in bt.pileup("chr3", POS0-60, POS0+60, stepper="nofilter", max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    c = {}
    for pr in col.pileups:
        a = pr.alignment
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail or pr.query_position is None: continue
        b = a.query_sequence[pr.query_position].upper()
        c[b] = c.get(b,0)+1
    consensus[col.reference_pos] = max(c, key=c.get)
alt_names = ["K00139:315:HKKFGBBXX:7:2224:12865:14924","K00139:315:HKKFGBBXX:1:2114:26050:32099","K00139:315:HKKFGBBXX:3:2214:18782:41663","K00139:315:HKKFGBBXX:5:1120:28435:8735"]
for col in bt.pileup("chr3", POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        a = pr.alignment
        if a.query_name in alt_names and pr.query_position is not None:
            qp = pr.query_position
            seq, qual = a.query_sequence, a.query_qualities
            print(f"== {a.query_name} rev={a.is_reverse} len={len(seq)} qpos={qp} enddist={min(qp,len(seq)-1-qp)}")
            mism = []
            for q,r in a.get_aligned_pairs(matches_only=True):
                if r is None or q is None: continue
                if POS0-60 <= r <= POS0+60 and q < len(seq):
                    refb = consensus.get(r)
                    if refb and seq[q].upper() != refb:
                        mism.append((r+1, seq[q].upper(), refb, qual[q]))
            print("   mismatches in window:", mish if False else mism)
            # indels
            ci = a.cigartuples
            print("   cigar:", a.cigarstring)
bt.close()
