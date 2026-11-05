import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr9", 32260558, "A", "C"
pos0 = pos - 1

def handle_group(h, name):
    t = collections.defaultdict(list)
    for r in h.fetch(chrom, pos0, pos):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        pairs = r.get_aligned_pairs(matches_only=True)
        off = next((q for q, rp in pairs if rp == pos0), None)
        if off is None: continue
        seq = r.query_sequence
        base = seq[off]
        t["ref" if base == ref else "alt" if base == alt else "other"].append(
            dict(ctx=seq[max(0,off-6):off]+'['+base+']'+seq[off+1:off+7], qlen=len(seq),
                 strand='-' if r.is_reverse else '+', nm=r.get_tag("NM") if r.has_tag("NM") else None))
    print(name)
    for g in ("alt","ref","other"):
        rs = t.get(g, [])
        print(f"-- {g} n={len(rs)}")
        if g == "alt":
            for x in rs: print("   ctx=%s qlen=%d strand=%s NM=%s" % (x['ctx'],x['qlen'],x['strand'],x['nm']))
        else:
            cc = collections.Counter(x['ctx'] for x in rs)
            for c, n in cc.most_common(10): print(f"    {n}x {c}")
            nms=[x['nm'] for x in rs if x['nm'] is not None]
            print("    NM med/mean:", statistics.median(nms) if nms else None, round(statistics.mean(nms),2) if nms else None)
            print("    strands +/-: %d/%d   qlen<=65: %d" % (sum(1 for x in rs if x['strand']=='+'), sum(1 for x in rs if x['strand']=='-'), sum(1 for x in rs if x['qlen']<=65)))

handle_group(open_tumor(), "TUMOR")
handle_group(open_normal(), "NORMAL")
