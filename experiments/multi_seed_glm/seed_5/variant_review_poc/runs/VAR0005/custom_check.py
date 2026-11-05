import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

pos = 77541275  # 1-based
chrom = "chr3"

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"== {name} ==")
    # count non-ref bases at pos and neighbors; also mismatches per read in +/-20bp window
    for p in range(pos-2, pos+3):
        cnt = collections.Counter()
        for r in fh.fetch(chrom, p-1, p):
            if r.is_duplicate or r.is_secondary or r.is_supplementary: continue
            a = r.get_aligned_pairs(matches_only=True)
            for rp, refp in a:
                if refp == p-1:
                    cnt[r.query_sequence[rp]] += 1
        print(p, dict(cnt))
    # mismatches within window per read containing alt base
    for r in fh.fetch(chrom, pos-31, pos+30):
        if r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        mm = []
        for rp, refp in r.get_aligned_pairs(matches_only=True):
            if pos-11 <= refp+1 <= pos+10:
                # need reference base; skip actual ref comparison, just count via NM in window is hard
                pass
        # instead print NM and any indels near site
        indel = [ (c[0], c[1]) for c in r.cigartuples if c[0] in (1,2) ]
        print(r.query_name[:20], "NM", r.get_tag("NM") if r.has_tag("NM") else None, "cigar", r.cigarstring, "indels", indel, "start", r.reference_start+1)
    fh.close()
