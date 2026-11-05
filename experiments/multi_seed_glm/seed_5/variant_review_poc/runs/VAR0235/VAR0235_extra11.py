import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr12", 11468314

def bases_at(fh, targets):
    out = {}
    for r in fh.fetch(CHROM, targets[0], targets[-1]):
        if r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        d = dict(r.get_aligned_pairs(matches_only=True))  # query_idx -> ref?? no: returns (ref,query)
        pairs = r.get_aligned_pairs(matches_only=True)
        seq = r.query_sequence; quals = r.query_qualities
        for refp, qi in pairs:
            if refp in targets:
                out.setdefault((r.query_name, r.reference_start, refp, r.cigarstring), set()).add(seq[qi])
    return out

def parse_md(md):
    """return list of (offset_from_read_start_0based, refbase) mismatches"""
    res = []; i = 0; off = 0
    num = ''
    while i < len(md):
        ch = md[i]
        if ch.isdigit(): num += ch
        else:
            off += int(num) if num else 0; num = ''
            if ch == '^':
                j = i+1; delstr = ''
                while j < len(md) and md[j].isalpha(): delstr += md[j]; j += 1
                res.append((off, 'DEL:' + delstr)); off += len(delstr); i = j; continue
            res.append((off, ch)); off += 1
        i += 1
    return res

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    alt, refmd = [], []
    posbases = collections.Counter()
    mdpos = collections.Counter()
    for r in fh.fetch(CHROM, POS-250, POS+250):
        if r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        md = None
        try: md = r.get_tag('MD')
        except KeyError: pass
        pairs = r.get_aligned_pairs(matches_only=True)
        seq = r.query_sequence; quals = r.query_qualities
        pmap = {refp: qi for refp, qi in pairs}
        base = seq[pmap[POS]] if POS in pmap else None
        if md is not None:
            start = r.reference_start
            for off, rb in parse_md(md):
                refp = start + off
                if refp != POS:
                    mdpos[(name, refp-POS, rb)] += 1
        if base == 'T' and POS in pmap:
            alt.append((r.query_name.split('HKKFGBBXX:')[-1], r.cigarstring, r.get_tag('NM') if r.has_tag('NM') else '?',
                        r.mapping_quality, quals[pmap[POS]], base,
                        [(off, rb) for off, rb in parse_md(md)] if md else 'noMD'))
    print("==", name, "alt reads:", len(alt))
    for a in alt: print("   ", a)
    print("  MD mismatch positions (all reads):", [(k, v) for k, v in sorted(mdpos.items())][:20])
    print("  total MD mismatch instances:", sum(mdpos.values()), "distinct other positions:", len({k[1] for k in mdpos}))
