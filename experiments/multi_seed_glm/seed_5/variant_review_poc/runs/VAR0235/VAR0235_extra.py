import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr12", 11468314
f_ref, f_alt = 'C', 'T'

def nm(read):
    for t in ("NM",):
        try:
            return read.get_tag(t)
        except KeyError:
            pass
    return None

def gather(fh):
    site = collections.defaultdict(list)
    for r in fh.fetch(CHROM, POS-150, POS+150):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        pos = r.get_reference_positions(full_length=True)
        if pos[POS-POS] is None: continue
        try: i = pos.index(POS)
        except ValueError: continue
        if pos[i] != POS: continue
        qi = [k for k, p in enumerate(pos) if p == POS][0]
        b = r.query_sequence[qi]
        q = r.query_qualities[qi]
        L = sum(1 for p in pos[:qi] if p is not None)
        R = sum(1 for p in pos[qi+1:] if p is not None)
        site[b].append(dict(qname=r.query_name, rev=r.is_reverse, bq=q, mq=r.mapping_quality,
                            nm=nm(r), L=L, R=R, start=r.reference_start,
                            cigar=r.cigarstring))
    return site

# mismatch profile: find all mismatch positions in alt reads vs ref bases of other reads
def mismatch_positions(fh, window=30000):
    # build reference from majority of high-BQ reads at each position across wider window
    from itertools import count
    refm = {}
    counts = collections.defaultdict(collections.Counter)
    for r in fh.fetch(CHROM, POS-window, POS+window):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        if r.mapping_quality < 20: continue
        for p, b in r.get_aligned_pairs(matches_only=True, with_seq=False):
            pass
        pos = r.get_reference_positions()
        seq = r.query_sequence
        for k, p in enumerate(pos):
            counts[p][seq[k]] += 1
    return {p: c.most_common(1)[0][0] for p, c in counts.items() if sum(c.values()) >= 10}

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    site = gather(fh)
    tot = sum(len(v) for v in site.values())
    print(f"== {name}: depth(primary,passing)={tot}", {k: len(v) for k, v in sorted(site.items())})
    ref_cons = mismatch_positions(fh)
    alt = site.get(f_alt, [])
    print("  alt NM dist:", collections.Counter(x['nm'] for x in alt))
    ref = site.get(f_ref, [])
    print("  ref NM dist:", collections.Counter(x['nm'] for x in ref))
    for x in alt:
        # list mismatch positions for this read
        print("  alt %s rev=%s bq=%d mq=%d NM=%s enddist L=%d R=%d" % (x['qname'], x['rev'], x['bq'], x['mq'], x['nm'], x['L'], x['R']))
    print("  enddist (min L,R) dist:", sorted((min(x['L'], x['R']) for x in alt)))
