"""Round 3: mate-level fragment check for alt fragments; local noise floor; ref context."""
import sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
pysam.set_verbosity(0)

CHROM, POS = "chr1", 28190250
P0 = POS - 1
ALT, REF = "A", "G"
W = 60

def md_mism(read):
    """0-based ref positions of mismatches (MD tag), correct parsing."""
    try:
        md = read.get_tag("MD") if read.has_tag("MD") else None
    except Exception:
        md = None
    if md is None:
        return None
    out, rp = set(), read.reference_start
    i = 0
    s = str(md)
    while i < len(s):
        m = re.match(r"(\d+)", s[i:])
        if m:
            rp += int(m.group(1)); i += len(m.group(1)); continue
        m = re.match(r"(\^[A-Z]+)", s[i:])
        if m:
            rp += len(m.group(1)) - 1; i += len(m.group(1)); continue
        c = s[i]
        out.add(rp); rp += 1; i += 1
    return out

def base_at_site(read):
    for (qp, rp) in read.get_aligned_pairs(matches_only=True):
        if rp == P0:
            return read.query_sequence[qp]
    return None

def summarize_read(r, mark=False):
    md = md_mism(r)
    mism_rel = None if md is None else sorted(((p - P0)) for p in md if abs(p - P0) <= 30)
    spans = r.reference_start <= P0 < r.reference_end
    print(f"   {'ALT' if mark else '   '} {r.query_name}: {'F' if not r.is_reverse else 'R'} "
          f"start={r.reference_start} refL={r.reference_length} spans_site={spans} "
          f"off5p={(P0 - r.reference_start) if spans else '-'} base@site={base_at_site(r) if spans else '-'} "
          f"NM={r.get_tag('NM') if r.has_tag('NM') else '?'} mism_rel30={mism_rel}")

def analyze(sample):
    bf = open_tumor() if sample == "tumor" else open_normal()
    print("=" * 30, sample.upper(), "=" * 30)
    reads = list(bf.fetch(CHROM, P0 - 200, P0 + 200))
    # find alt fragments by name
    altnames = set()
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        if r.reference_start <= P0 < r.reference_end and base_at_site(r) == ALT:
            altnames.add(r.query_name)
    print(f"alt fragments: {len(altnames)}")
    for r in sorted(reads, key=lambda x: (x.query_name not in altnames, x.query_name, x.is_read2)):
        if r.query_name in altnames and not (r.is_secondary or r.is_supplementary):
            summarize_read(r, mark=True)
    bf.close()

def noise_floor(sample, win=W):
    bf = open_tumor() if sample == "tumor" else open_normal()
    refseq = []
    # build reference by consensus of high-quality NM=0 long reads
    lo, hi = P0 - win, P0 + win
    pile = collections.defaultdict(collections.Counter)
    for r in bf.fetch(CHROM, lo, hi):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        for (qp, rp) in r.get_aligned_pairs(matches_only=True):
            if lo <= rp < hi:
                pile[rp][r.query_sequence[qp]] += 1
    print(f"-- {sample} noise floor +/-{win}bp: positions (non-site) with >=3 non-consensus bases --")
    for rp in sorted(pile):
        if rp == P0: continue
        top, cnt = pile[rp].most_common(1)[0]
        tot = sum(pile[rp].values())
        non = tot - cnt
        if non >= 3:
            print(f"   pos{rp+1}: {dict(pile[rp])} tot={tot}")
    tot, cnt = sum(pile[P0].values()), pile[P0][REF]
    print(f"   SITE: {dict(pile[P0])} tot={tot}")
    return bf, pile, lo, hi

def context_bq(sample):
    """alt base identity of mismatches near site + base qualities at site for ref reads"""
    bf, pile, lo, hi = noise_floor(sample)
    bf.close()

if __name__ == "__main__":
    for s in ("tumor", "normal"):
        analyze(s)
        print()
        noise_floor(s)
        print()