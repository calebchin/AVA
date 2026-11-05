#!/usr/bin/env python3
# VAR0047 follow-up probe: flag/orientation structure, ref consensus near locus,
# alt-read BQ vs neighbours at same read offset, and mate overlap check.
import sys, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Scripts_placeholder" if False else "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr8", 70554019, "A", "T"
POS0 = POS - 1
bt = bam_access.open_tumor()
bn = bam_access.open_normal()

for name, bam in (("TUMOR", bt), ("NORMAL", bn)):
    print("=====", name, "=====")
    flags = collections.Counter()
    refs, alts = [], []
    for r in bam.fetch(CHROM, POS0, POS):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions(full_length=False)
        if POS0 not in rp:
            continue
        qi = rp.index(POS0)
        flags[(r.flag & 0xC0) >> 6 or 0, r.is_reverse] = flags[(r.flag & 0xC0) >> 6 or 0, r.is_reverse] + 0  # placeholder
        rec = dict(flag=r.flag, rev=r.is_reverse, first=r.is_read1, second=r.is_read2,
                   bq=r.query_qualities[qi], base=r.query_sequence[qi], start=r.reference_start,
                   nm=r.get_tag("NM") if r.has_tag("NM") else None, qi=qi, len=r.query_length)
        (alts if r.query_sequence[qi] == ALT else refs).append(rec)
    print("ref flags:", collections.Counter(x["flag"] & 0x1FF for x in refs))
    print("ref read1/count, read2/count, fwd, rev:",
          sum(x["first"] for x in refs), sum(x["second"] for x in refs),
          sum(not x["rev"] for x in refs), sum(x["rev"] for x in refs))
    print("alt flags:", collections.Counter(x["flag"] & 0x1FF for x in alts))
    print("alt read1/read2:", sum(x["first"] for x in alts), sum(x["second"] for x in alts))

    # ref consensus over +-15bp window using ref reads only
    votes = {}
    for x in refs:
        r2 = None
    # re-walk to build consensus
    cons = collections.defaultdict(collections.Counter)
    qual = collections.defaultdict(list)
    for r in bam.fetch(CHROM, POS0 - 20, POS + 20):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions(full_length=False)
        if POS0 not in rp:
            continue
        isalt = r.query_sequence[rp.index(POS0)] == ALT
        for p, b, q in zip(rp, r.query_sequence, r.query_qualities):
            if p is not None and abs(p - POS0) <= 15:
                cons[p][(b, isalt)] += 1
                qual[p].append(q)
    print("%-10s %-22s %-22s" % ("pos", "ref-reads(ref_count/base)", "alt-reads(base)"))
    for p in sorted(cons):
        rc = sum(v for (b, ia), v in cons[p].items() if not ia)
        ab = [(b, v) for (b, ia), v in cons[p].items() if ia]
        rb = [b for (b, ia), v in cons[p].items() if not ia for _ in range(v)]
        top = collections.Counter(rb).most_common(1)[0] if rb else ("-", 0)
        print("%-10d altreads=%-2d refreads=%-3d refbase=%s(%d) altbases=%s" % (p, sum(v for _, v in ab), rc, top[0], top[1], ab[:4]))

# check alt reads' ends: how far from right end relative to read length
print("---- alt reads: offset fraction ----")