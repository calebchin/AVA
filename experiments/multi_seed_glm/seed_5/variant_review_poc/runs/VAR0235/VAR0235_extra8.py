import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr12", 11468314

# reference proxy: normal consensus (matched normal, high quality)
nc = collections.defaultdict(collections.Counter)
fn = open_normal()
for r in fn.fetch(CHROM, POS-250, POS+250):
    if r.mapping_quality < 20 or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
    for p, b in zip(r.get_reference_positions(), r.query_sequence): nc[p][b] += 1
norm_cons = {p: c.most_common(1)[0][0] for p, c in nc.items() if sum(c.values()) >= 20}

targets = {'K00139:315:HKKFGBFXX:1:2210:5598:28812', 'K00139:315:HKKFGBBXX:3:1204:16996:19934',
           'K00139:315:HKKFGBBXX:1:2107:1527:7030', 'K00139:315:HKKFGBBXX:3:2228:7932:20338',
           'K00139:315:HKKFGBBXX:7:2109:14093:42191', 'K00139:315:HKKFGBBXX:5:1223:23543:12076',
           'K00139:315:HKKFGBBXX:1:1212:18397:31572'}
fh = open_tumor()
for r in fh.fetch(CHROM, POS-250, POS+250):
    if r.query_name not in targets: continue
    if r.reference_length < 100: continue
    ev = []
    for qi, ref in r.get_aligned_pairs():
        if ref is None and qi is not None: ev.append("INS_q%d" % qi)
        elif qi is None and ref is not None: ev.append("DEL_off%+d" % (ref-POS))
        elif qi is not None and ref is not None:
            b = r.query_sequence[qi]; nref = norm_cons.get(ref)
            if nref is None: continue
            if b != nref:
                ev.append("off%+d %s>%s bq%d (tumMaj?)" % (ref-POS, nref, b, r.query_qualities[qi]))
    # tumor majority at those spots
    tc = collections.defaultdict(collections.Counter)
    ft = open_tumor()
    print(r.query_name.split('HKKFGBBXX:')[-1], r.cigarstring, "NM=%d" % r.get_tag('NM'))
    for x in ev:
        if x.startswith('off'):
            off = int(x.split()[0][3:])
            refp = POS + off
    print("   ", ev)
