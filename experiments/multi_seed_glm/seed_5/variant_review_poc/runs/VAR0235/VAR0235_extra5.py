import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr12", 11468314
fh = open_tumor()
counts = collections.defaultdict(collections.Counter)
for r in fh.fetch(CHROM, POS-250, POS+250):
    if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    for p, b in zip(r.get_reference_positions(), r.query_sequence): counts[p][b] += 1
cons = {p: c.most_common(1)[0][0] for p, c in counts.items() if sum(c.values()) >= 20}

def extras(r):
    ev = []
    pos = r.get_reference_positions()
    for qi, ref in r.get_aligned_pairs():
        if ref is None and qi is not None:
            ev.append("INS_off?%s bq%d" % (seq[qi], r.query_qualities[qi]))
        elif qi is None and ref is not None:
            ev.append("DEL_off%+d" % (ref-POS))
        elif qi is not None and ref is not None and ref != POS and ref in cons and seq[qi] != cons[ref]:
            ev.append("MM_off%+d %s>%s bq%d" % (ref-POS, cons[ref], seq[qi], r.query_qualities[qi]))
    return ev

print("--- TUMOR alt reads (extra mismatches/indels) ---")
for r in fh.fetch(CHROM, POS-250, POS+250):
    if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    pos = r.get_reference_positions(); seq = r.query_sequence
    if POS not in pos: continue
    if seq[pos.index(POS)] != 'T': continue
    # context: first INS offset unknown here; add read start
    print("%s NM=%d start=%d cigar=%s extra=%s" % (r.query_name, r.get_tag('NM'), r.reference_start, r.cigarstring, extras(r)))
print("--- TUMOR ref reads NM>=3 (control) ---")
n3 = 0
for r in fh.fetch(CHROM, POS-250, POS+250):
    if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    pos = r.get_reference_positions(); seq = r.query_sequence
    if POS not in pos: continue
    if seq[pos.index(POS)] != 'C': continue
    if r.get_tag('NM') >= 3:
        n3 += 1
        print("%s NM=%d extra=%s" % (r.query_name, r.get_tag('NM'), extras(r)))
print("count NM>=3 ref:", n3)
