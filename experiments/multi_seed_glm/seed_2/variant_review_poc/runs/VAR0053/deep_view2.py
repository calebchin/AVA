"""Second-pass focused analysis for VAR0053 chr19:31034174 C>T (my own scratch script).

Questions:
 1. Are the 5 alt reads only the pileup's lowest-BQ reads? Global read-quality view.
 2. R1/R2 and pair-orientation composition of alt vs ref reads at the site.
 3. BQ-vs-offset profile: how does BQ decay; where do the site calls sit per read?
 4. Per-position low-BQ call behaviour across the +-40bp window (is C>T excess local?).
 5. Fisher-ish contingency: tumor vs normal alt counts (2x2, exact).
"""
import sys, json, collections, math
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr19", 31034174, "C", "T"
POS0 = POS - 1

def collect(bam, lo, hi):
    rows = []
    for r in bam.fetch(CHROM, POS0 - lo, POS0 + hi):
        if r.is_secondary or r.is_supplementary or r.reference_end is None:
            continue
        seq, qual = r.query_sequence, r.query_qualities
        refpos2q = {}
        qp = 0
        for op, l in r.cigartuples:
            if op == 4: qp += l
            elif op in (0, 7, 8):
                for k in range(l): refpos2q[r.reference_start + k] = qp + k
                qp += l
            elif op == 1: qp += l
        rows.append((r, seq, qual, refpos2q))
    return rows

def site_view(bam):
    rows = collect(bam, 0, 1)
    out = []
    for r, seq, qual, m in rows:
        qi = m.get(POS0)
        if qi is None: continue
        base = seq[qi]
        bq = qual[qi]
        rmean = sum(qual)/len(qual)
        # orient: 3' end distance in query coords
        strand = "-" if r.is_reverse else "+"
        d3 = qi if r.is_reverse else len(seq)-1-qi
        d5 = len(seq)-1-qi if r.is_reverse else qi
        orient = None
        mate_rev = r.mate_is_reverse if r.mate_is_reverse is not None else None
        if r.is_reverse: orient = "R2fwd" if not r.is_read2 else "?"
        out.append({
            "qname": r.query_name, "base": base, "bq_at_site": bq,
            "strand": strand, "read_num": 2 if r.is_read2 else 1,
            "pair_orient": ("F" if not r.is_reverse else "R") + ("F" if (r.mate_is_reverse is False) else "R") if r.is_paired else "unp",
            "rlen": len(seq), "read_mean_bq": round(rmean,1), "read_min_bq": min(qual),
            "d3_end": d3, "d5_end": d5, "mapq": r.mapping_quality,
            "start": r.reference_start+1, "end": r.reference_end,
        })
    return out

for name, bam in (("tumor", open_tumor()), ("normal", open_normal())):
    site = site_view(bam)
    print("==", name, "site reads:", len(site))
    for s in sorted(site, key=lambda x: x["bq_at_site"]):
        print("  ", s["qname"], s["base"], "bq", s["bq_at_site"], "strand", s["strand"],
              "rn", s["read_num"], "orient", s["pair_orient"], "rlen", s["rlen"],
              "meanbq", s["read_mean_bq"], "minbq", s["read_min_bq"], "d3", s["d3_end"], "d5", s["d5_end"])
    # composition
    alt = [s for s in site if s["base"] == ALT]
    ref = [s for s in site if s["base"] == REF]
    print("   composition counts (base, bq bins):", collections.Counter(
        (s["base"], "bq<=11" if s["bq_at_site"] <= 11 else ("bq<20" if s["bq_at_site"] < 20 else "bq>=20")) for s in site))
    print("   alt read_num:", collections.Counter(s["read_num"] for s in alt),
          " ref read_num:", collections.Counter(s["read_num"] for s in ref))
    print("   alt orient:", collections.Counter(s["pair_orient"] for s in alt),
          " ref orient:", collections.Counter(s["pair_orient"] for s in ref))
    print("   alt mean-read-BQ:", [s["read_mean_bq"] for s in alt],
          " ref mean-read-BQ (median):", sorted(s["read_mean_bq"] for s in ref)[len(ref)//2])

# BQ vs offset profile + per-position low-BQ behaviour in +-40 window
def profile(bam):
    rows = collect(bam, 40, 40)
    import statistics
    by_off = collections.defaultdict(list)
    for r, seq, qual, m in rows:
        for rp, qi in m.items():
            if -40 <= rp - POS0 <= 40 and qi < len(qual):
                by_off[rp - POS0].append(qual[qi])
    med = {o: statistics.median(v) for o, v in sorted(by_off.items())}
    low_by_off = {o: sum(1 for x in v if x <= 11) for o, v in sorted(by_off.items())}
    n_by_off = {o: len(v) for o, v in sorted(by_off.items())}
    # consensus per position
    cons = {}
    for o in med:
        c = collections.Counter()
        for r, seq, qual, m in rows:
            qi = m.get(POS0 + o)
            if qi is None or qi >= len(seq): continue
            if qual[qi] >= 20: c[seq[qi]] += 1
        cons[o] = c.most_common(1)[0][0] if c else "?"
    # low-BQ base calls at each position
    lowcalls = {}
    for o in med:
        c = collections.Counter()
        for r, seq, qual, m in rows:
            qi = m.get(POS0 + o)
            if qi is None or qi >= len(seq): continue
            if qual[qi] <= 11: c[seq[qi]] += 1
        lowcalls[o] = dict(c)
    return med, low_by_off, n_by_off, cons, lowcalls

for name, bam in (("tumor", open_tumor()), ("normal", open_normal())):
    med, low, nn, cons, lowcalls = profile(bam)
    print("==", name, "BQ median by offset (-40..+40 around site):")
    print("   ", " ".join(f"{o:+d}:{med[o]:.0f}" for o in med))
    print("    consensus:", " ".join(cons[o] for o in sorted(cons)))
    print("    n_lowBQ11 per offset:", lowcalls)