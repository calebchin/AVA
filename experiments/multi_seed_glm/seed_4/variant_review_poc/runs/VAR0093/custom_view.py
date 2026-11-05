import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

TARGET = 24163946
ALT_NAMES = {"K00139:315:HKKFGBBXX:5:1201:8348:38006", "K00139:315:HKKFGBBXX:7:1102:27451:35756"}

with open_tumor() as sf:
    for r in sf.fetch("chr15", TARGET, TARGET+1):
        if r.query_name not in ALT_NAMES or r.is_secondary or r.is_supplementary:
            continue
        print("=== ALT read", r.query_name, "start", r.reference_start, "end", r.reference_end, "mq", r.mapping_quality, "cigar", r.cigarstring)
        pairs = r.get_aligned_pairs(matches_only=True)
        for a, b in pairs:
            rp = r.reference_start + b
            if rp == TARGET:
                print("  variant at query offset", a, "of", len(r.query_sequence))
        # mismatches: compare base to ref via md-like: use ref sequence unavailable; use NM positions via tag MD
        md = r.get_tag("MD") if r.has_tag("MD") else None
        print("  MD:", md, "NM:", r.get_tag("NM"))
    # count ref reads by mapq bucket
    from collections import Counter
    mq = Counter()
    for r in sf.fetch("chr15", TARGET, TARGET+1):
        if r.is_secondary or r.is_supplementary: continue
        if r.query_name in ALT_NAMES: continue
        mq[r.mapping_quality] += 1
    print("ref MQ distribution:", dict(sorted(mq.items())))