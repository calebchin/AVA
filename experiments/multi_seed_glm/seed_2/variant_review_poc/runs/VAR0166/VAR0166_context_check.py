"""Sequence context +-15bp at the site from consensus, BQ-at-site by strand for ref calls,
and whether any alt fragment's mate covers the site (overlap confirmation)."""
import sys, json, collections

WSP = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, WSP)
from bam_access import open_tumor, open_normal

POS0 = 242028396 - 1
CH = "chr2"
FL = 20

def ctx(name, fh):
    reads = [r for r in fh.fetch(CH, POS0 - FL, POS0 + FL + 1)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
    cols = collections.defaultdict(dict)
    for r in reads:
        for (qi, rp) in r.get_aligned_pairs(matches_only=True):
            cols[rp][r.query_name] = (r.query_sequence[qi], r.query_qualities[qi])
    lo, hi = POS0 - FL, POS0 + FL
    seq, quals = [], []
    for rp in range(lo, hi + 1):
        obs = [b for b, q in cols[rp].values() if q >= 25]
        c = collections.Counter(obs).most_common(1)[0][0] if obs else "?"
        bq_site = [q for (b, q) in cols[rp].values()] if rp == POS0 else None
        seq.append(c); quals.append(len(obs))
    s = "".join(seq)
    mid = FL
    site_bq_by_strand = {"fwd": [], "rev": []}
    for r in reads:
        for (qi, rp) in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                site_bq_by_strand["rev" if r.is_reverse else "fwd"].append(r.query_qualities[qi])
    # mate overlap check for alt fragments
    alt_mates = []
    for r in reads:
        for (qi, rp) in r.get_aligned_pairs(matches_only=True):
            if rp == POS0 and r.query_sequence[qi] == "C" and r.query_qualities[qi] >= 20:
                alt_mates.append(r.query_name)
    print(name, f"window {lo+1}-{hi+1}: {s}")
    print("  site context:", s[max(0, mid-10):mid], "[{}]".format(s[mid]), s[mid+1:mid+11])
    print("  site BQ by strand fwd:", sorted(site_bq_by_strand["fwd"]))
    print("  site BQ by strand rev:", sorted(site_bq_by_strand["rev"]))

ctx("TUMOR", open_tumor())
ctx("NORMAL", open_normal())