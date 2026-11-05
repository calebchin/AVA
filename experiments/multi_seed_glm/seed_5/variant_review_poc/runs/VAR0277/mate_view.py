"""Second view: mate-chr composition background + mate reads at chr14 region for VAR0277."""
import sys, collections, statistics
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr5", 84428649
VPOS = 84428650

def mates(fh, name, region_lo=POS0-400, region_hi=POS0+400):
    print(f"===== {name}: mate composition of reads overlapping locus =====")
    reads = list(fh.fetch(CHROM, region_lo, region_hi))
    prim = [r for r in reads if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
    # take one read per fragment overlapping the exact position
    per = {}
    for r in prim:
        if r.reference_start <= POS0 < r.reference_end:
            key = (r.query_name, r.flag & 0xC0)
            if key not in per:
                per[key] = r
    comp = Counter()
    mq_ref, mq_alt = [], []
    for r in per.values():
        mrn = fh.get_reference_name(r.next_reference_id) if r.next_reference_id >= 0 else "unmapped"
        comp[(mrn if mrn == CHROM else mrn, not r.is_proper_pair)] += 1
    print("mate-chrom counts among primary reads spanning pos:", comp.most_common(10))
    # MQ and NM by call, restricted to reads whose mate is elsewhere
    for label, fn in (("reads w/ mate on chr14", lambda r: fh.get_reference_name(r.next_reference_id) == "chr14" if r.next_reference_id >= 0 else False),
                      ("reads w/ mate on same chr", lambda r: r.next_reference_id == r.reference_id)):
        sub = [r for r in per.values() if fn(r)]
        if not sub: continue
        base = Counter()
        for r in sub:
            # get base at VPOS
            for p, q in r.get_aligned_pairs(matches_only=True):
                if p + 1 == VPOS:
                    base[r.query_sequence[q]] += 1
                    break
        print(f"  {label}: n={len(sub)} MQ med={statistics.median([r.mapping_quality for r in sub])} "
              f"MQ<20={sum(1 for r in sub if r.mapping_quality < 20)} NM med={statistics.median([r.get_tag('NM') if r.has_tag('NM') else 0 for r in sub])} "
              f"bases@pos={base.most_common()}")

    # mate reads of the chr14 mates: what's at chr14 68395-68396M?
    print("-- mate reads on chr14:68,395,700-68,396,300 --")
    m14 = list(fh.fetch("chr14", 68395700, 68396300))
    print(f"  reads in chr14 region: {len(m14)}")
    names = set(r.query_name for r in per.values() if fh.get_reference_name(r.next_reference_id) == "chr14" if r.next_reference_id >= 0)
    # check pileup at chr14 corresponding positions for reads whose OTHER end maps to chr5 here
    m14_names = {}
    for r in m14:
        if not (r.is_unmapped or r.is_secondary or r.is_supplementary):
            m14_names.setdefault((r.query_name, r.flag & 0xC0), []).append(r)
    # for pairs where mate read is here: both pair members
    both = []
    for r in per.values():
        if fh.get_reference_name(r.next_reference_id) == "chr14" if r.next_reference_id >= 0 else False:
            for (n, f), lst in m14_names.items():
                if n == r.query_name:
                    for m in lst:
                        both.append((r, m))
    print(f"  number of pair members present in both loci: {len(both)}")
    for r, m in both[:10]:
        print(f"   pair {r.query_name}: chr5 read MQ={r.mapping_quality} NM={r.get_tag('NM') if r.has_tag('NM') else '-'} cigar={r.cigarstring[:40]} | chr14 mate MQ={m.mapping_quality} NM={m.get_tag('NM') if m.has_tag('NM') else '-'} cigar={m.cigarstring[:40]}")

open_tumor  # noqa
analyze_fh = open_tumor()
mates(analyze_fh, "TUMOR")
mates(open_normal(), "NORMAL")