import sys, re, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr12", 11468314

def left_clip(cstr):
    if not cstr: return 0
    m = re.match(r'^(\d+)([SH])', cstr)
    return int(m.group(1)) if m and m.group(2) == 'S' else 0

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    base_at = collections.defaultdict(collections.Counter)
    alt = []
    for r in fh.fetch(CHROM, POS-250, POS+250):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or not r.cigarstring: continue
        lc = left_clip(r.cigarstring)
        rpos = r.get_reference_positions()
        seq = r.query_sequence; q = r.query_qualities
        for k, p in enumerate(rpos):
            qi = k + lc
            if qi >= len(seq): continue
            base_at[p][seq[qi]] += 1
            if p == POS:
                alt.append((r.query_name.split('HKKFGBBXX:')[-1], r.cigarstring, r.get_tag('NM') if r.has_tag('NM') else '?', r.mapping_quality, q[qi], seq[qi], r.reference_start, r.is_reverse))
    print("==", name, "base@POS:", dict(base_at.get(POS, {})))
    for a in alt: print("   ", a)
    for off in (99, 100, 101, -40, -14):
        print("   base@off%+d:" % off, dict(base_at.get(POS+off, {})))
