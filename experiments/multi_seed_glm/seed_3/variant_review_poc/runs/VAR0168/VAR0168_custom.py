import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

pos0 = 78567403 - 1
for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    counts = {'A':0,'C':0,'G':0,'T':0,'del':0,'other':0}
    detail = []
    for r in fh.fetch("chr10", pos0-2, pos0+3):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        for qpos, rpos in r.get_aligned_pairs():
            if rpos == pos0:
                if qpos is None:
                    counts['del'] += 1
                    detail.append(('DEL', r.mapping_quality))
                else:
                    base = seq[qpos]
                    q = quals[qpos]
                    if base == 'T':
                        counts['T'] += 1
                    elif base in counts:
                        counts[base] += 1
                        detail.append((base, q, r.mapping_quality, r.is_reverse, r.query_name))
                    else:
                        counts['other'] += 1
                        detail.append((base, q, r.mapping_quality, r.is_reverse, r.query_name))
    print(name, counts)
    for d in detail[:20]:
        print("   ", d)
    fh.close()

# neighbor baseline: non-ref bases within +/-5bp window (context check)
for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    nonref = {}
    for r in fh.fetch("chr10", pos0-5, pos0+6):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        for qpos, rpos in r.get_aligned_pairs():
            if rpos is None or qpos is None or rpos == pos0:
                continue
            base = seq[qpos]
            if base != 'T' and rpos >= pos0-5 and rpos <= pos0+5:
                # only count mismatches vs the reference char at that spot is unknown; count alt-C specifically
                if base == 'C':
                    nonref.setdefault(rpos+1, 0)
                    nonref[rpos+1] += 1
    print(name, "C-bases in +/-5bp window (positions 1-based):", nonref)
    fh.close()
