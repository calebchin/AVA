import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr4", 179201804 - 1  # 0-based

tf = open_tumor()
alt_reads = []
for r in tf.fetch(CHROM, POS0, POS0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    if r.reference_start is not None and r.reference_start <= POS0 < r.reference_end and r.query_sequence:
        k = POS0 - r.reference_start
        if r.query_sequence[k] == "T":
            alt_reads.append(r)

print("alt read count:", len(alt_reads))
qname = None
for r in alt_reads:
    qname = r.query_name
    k = POS0 - r.reference_start
    q = r.query_qualities
    print("read:", r.query_name, "start:", r.reference_start, "end:", r.reference_end,
          "len:", r.infer_query_length(), "cigar:", r.cigarstring,
          "mq:", r.mapping_quality, "bq@site:", q[k], "nm:", r.get_tag("NM") if r.has_tag("NM") else None)
    print("cigar:", r.cigarstring)
    qv = list(q)
    print("bq min/median/max:", min(qv), sorted(qv)[len(qv)//2], max(qv))
    print("num bq<20:", sum(1 for x in qv if x < 20), "num bq<25:", sum(1 for x in qv if x < 25))
    # count mismatches vs the pileup consensus at every aligned base (ref = majority at each depth position)
    # instead: count M positions where read base differs from consensus of other reads at same pos
    cons = {}
    for rr in tf.fetch(CHROM, r.reference_start, r.reference_end):
        if rr.is_unmapped or rr.is_secondary or rr.is_supplementary or rr.is_duplicate or rr.query_sequence is None:
            continue
        refp = rr.reference_start
        qi = 0
        for op, ol in rr.cigar:
            if op in (0, 7, 8):
                for i in range(ol):
                    p = refp + i
                    if qi + i < len(rr.query_sequence):
                        cons.setdefault(p, {})
                        b = rr.query_sequence[qi + i]
                        cons[p][b] = cons[p].get(b, 0) + 1
                refp += ol
                qi += ol
            elif op in (2, 3):
                refp += ol
            elif op in (1, 4):
                qi += ol
    mm = []
    refp = r.reference_start
    qi = 0
    for op, ol in r.cigar:
        if op == 0:
            for i in range(ol):
                p = refp + i
                b = r.query_sequence[qi + i]
                cc = cons.get(p, {})
                tot = sum(cc.values())
                top = max(cc.items(), key=lambda kv: kv[1]) if cc else (b, 1)
                if top[0] != b and top[1] >= 10 and b in cc:
                    mm.append((p + 1, b, top[0], round(top[1] / tot, 2)))
            refp += ol
            qi += ol
        elif op in (2, 3):
            refp += ol
        elif op in (1, 4):
            qi += ol
    print("mismatch-vs-consensus positions (pos, readbase, consensus, frac):", mm)
    if qname:
        print("--- mate of", qname, ":")
        try:
            m = tf.mate(r)
            if m is not None and m.query_sequence:
                mp0 = m.reference_start
                # variant offset in mate if it overlaps the locus
                if mp0 <= POS0 < (m.reference_end or 0):
                    kk = POS0 - mp0
                    print("   mate overlaps locus: base", m.query_sequence[kk], "bq", m.query_qualities[kk],
                          "strand", "-" if m.is_reverse else "+", "start", mp0,
                          "cigar", m.cigarstring, "mq", m.mapping_quality,
                          "nm", m.get_tag("NM") if m.has_tag("NM") else None)
                else:
                    print("   mate does not overlap locus: start", mp0, "end", m.reference_end)
        except Exception as e:
            print("   mate lookup failed:", type(e).__name__, e)

print()
print("=== locus base composition in tumor (strand-split) ===")
from collections import Counter
for rr in tf.fetch(CHROM, POS0, POS0 + 1):
    if rr.is_secondary or rr.is_supplementary or rr.query_sequence is None:
        continue
    if rr.reference_start <= POS0 < rr.reference_end:
        k = POS0 - rr.reference_start
        print(rr.query_name[:20], "strand:", "+" if not rr.is_reverse else "-",
              "base:", rr.query_sequence[k], "bq:", rr.query_qualities[k], "mq:", rr.mapping_quality,
              "start:", rr.reference_start)
print()
print("=== normal: any soft support? neighbor mismatches already 0 alts; check alt-like bases within +/-3bp window near locus in normal ===")
nf = open_normal()
win = Counter()
for rr in nf.fetch(CHROM, POS0 - 3, POS0 + 4):
    if rr.is_secondary or rr.is_supplementary or rr.query_sequence is None:
        continue
    refp = rr.reference_start
    qi = 0
    for op, ol in rr.cigar:
        if op == 0:
            for i in range(ol):
                p = refp + i
                if POS0 - 3 <= p <= POS0 + 3 and qi + i < len(rr.query_sequence):
                    win[(p - POS0, rr.query_sequence[qi + i])] = win.get((p - POS0, rr.query_sequence[qi + i]), 0)
            refp += ol
            qi += ol
        elif op in (2, 3):
            refp += ol
        elif op in (1, 4):
            qi += ol
# tally offset->base counts across pileup
tally = {}
for rr in nf.fetch(CHROM, POS0 - 3, POS0 + 4):
    if rr.is_secondary or rr.is_supplementary or rr.query_sequence is None:
        continue
    refp = rr.reference_start
    qi = 0
    for op, ol in rr.cigar:
        if op == 0:
            for i in range(ol):
                p = refp + i
                if POS0 - 3 <= p <= POS0 + 3 and qi + i < len(rr.query_sequence):
                    tally.setdefault(p - POS0, Counter())[rr.query_sequence[qi + i]] += 1
            refp += ol
            qi += ol
        elif op in (2, 3):
            refp += ol
        elif op in (1, 4):
            qi += ol
for off in sorted(tally):
    c = dict(tally[off])
    tot = sum(c.values())
    print("offset", off, "depth~", tot, "bases:", c)