import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
CHROM, POS = "chr12", 11468314
fh = open_tumor()

# consensus
counts = collections.defaultdict(collections.Counter)
for r in fh.fetch(CHROM, POS-300, POS+300):
    if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    pos = r.get_reference_positions(); seq = r.query_sequence
    for k, p in enumerate(pos): counts[p][seq[k]] += 1
cons = {p: c.most_common(1)[0][0] for p, c in counts.items() if sum(c.values()) >= 20}

for r in fh.fetch(CHROM, POS-300, POS+300):
    if '11830:44142' not in r.query_name: continue
    print("read", r.query_name, "start", r.reference_start, "end", r.reference_end, "cigar", r.cigarstring, "NM", r.get_tag('NM'), "rev", r.is_reverse)
    pairs = r.get_aligned_pairs(with_seq=False)
    seq = r.query_sequence; quals = r.query_qualities
    for qi, ref in pairs:
        if ref is None:
            print("   Q%d ins %s" % (qi, seq[qi])); continue
        if qi is None:
            print("   %d del (ref %s)" % (ref, cons.get(ref))); continue
        c = cons.get(ref); b = seq[qi]
        mark = ""
        if c and b != c: mark = "  <== MISMATCH offset %+(d)" % (ref-POS)
        if mark or ref == POS:
            print("   ref=%d off=%+d refbase=%s read=%s bq=%d%s" % (ref, ref-POS, c, b, quals[qi], mark.replace("%+(d)", "offset=%d" % (ref-POS))))
