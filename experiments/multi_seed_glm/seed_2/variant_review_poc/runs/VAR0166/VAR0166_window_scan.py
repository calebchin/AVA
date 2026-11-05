"""Neighborhood mismatch scan: are there recurrent forward-strand C errors near read
ends in this window (systematic-error signature), and how does the alt site compare?
Also: per-read site position/BQ split by strand for ref calls, and alt-site recurrence
in the NORMAL window (both samples, +/-60bp)."""
import sys, sys, json, collections

WSP = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, WSP)
from bam_access import open_tumor, open_normal

POS0 = 242028396 - 1
W = 60
CH = "chr2"

def scan(name, fh):
    reads = [r for r in fh.fetch(CH, POS0 - W, POS0 + W + 1)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
    # consensus reference per position: majority base among high-BQ aligned reads
    cols = {}
    for r in reads:
        for (qi, rp) in r.get_aligned_pairs(matches_only=True):
            cols.setdefault(rp, []).append((r.query_sequence[qi], r.query_qualities[qi]))
    consensus = {}
    for rp, obs in cols.items():
        hi = [b for b, q in obs if q >= 25]
        if not hi:
            continue
        c = collections.Counter(hi).most_common(1)[0]
        consensus[rp] = (c[0], len(hi), len(obs))
    # mismatch counts by position, split strand; only BQ>=25 mismatches vs consensus
    mism = collections.defaultdict(collections.Counter)
    alts_by_pos = collections.defaultdict(list)
    for r in reads:
        st = "-" if r.is_reverse else "+"
        for (qi, rp) in r.get_aligned_pairs(matches_only=True):
            if rp not in consensus:
                continue
            b = r.query_sequence[qi]
            if b != consensus[rp][0]:
                mism[rp][(st, b)] += 1
                if r.query_qualities[qi] >= 25:
                    alts_by_pos[rp].append((st, b, r.query_qualities[qi]))
    cov = {rp: consensus[rp][1] for rp in consensus}
    # report positions with any mismatch (BQ>=25) other than the alt site
    rows = []
    for rp in sorted(mism):
        if rp == POS0:
            continue
        c = mism[rp]
        mism_txt = ",".join(f"{st}:{b}={v}" for (st, b), v in sorted(c.items()))
        if sum(v for v in c.values()) >= 1 and alts_by_pos.get(rp):
            rows.append(f"pos={rp+1} cons={consensus[rp][0]} cov={cov.get(rp)} mism[{mism_txt}] hibq={len(alts_by_pos[rp])}")
    return {"sample": name, "n_reads": len(reads), "alt_site": {
        "consensus": consensus.get(POS0), "mism_by_strand": sorted(f"{st}:{b}={v}" for (st, b), v in mism[POS0].items())}, "other_mismatch_rows": rows}

t = scan("tumor", open_tumor())
n = scan("normal", open_normal())
for s, d in (("TUMOR", t), ("NORMAL", n)):
    print(s, "reads:", d["n_reads"], "alt_site cons:", d["alt_site"]["consensus"], "mism:", d["alt_site"]["mism_by_strand"])
    for r in d["other_mismatch_rows"]:
        print("  ", r)