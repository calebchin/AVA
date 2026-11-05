"""VAR0338 pass 4: identify, read-by-read, who carries the alternative base at
97951035 (+0), 97951036 (+1), 97951084 (+49), 97951092 (+57); group by fragment;
local-consensus mismatch profile of alt fragments' mates."""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor  # noqa: E402

CHROM, POS0 = "chr7", 97951035 - 1


def consensus_of(f, lo, hi):
    counts = collections.defaultdict(collections.Counter)
    for read in f.fetch(CHROM, lo, hi):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        qpos = 0
        rpos = read.reference_start
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(ln):
                    counts[rpos + i][read.query_sequence[qpos + i].upper()] += 1
                qpos += ln
                rpos += ln
            elif op == 1:
                qpos += ln
            elif op == 2:
                rpos += ln
            elif op == 4:
                qpos += ln
    return {p: c.most_common(1)[0][0] for p, c in counts.items() if sum(c.values()) >= 5}


f = open_tumor()
targets = {0: POS0, 1: POS0 + 1, 49: POS0 + 49, 57: POS0 + 57}
carry = {o: set() for o in targets}
meta = {}
for read in f.fetch(CHROM, POS0 - 100, POS0 + 120):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    qpos = 0
    rpos = read.reference_start
    span = set(range(read.reference_start, read.reference_end))
    bases = {}
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(ln):
                bases[rpos + i] = read.query_sequence[qpos + i].upper()
            qpos += ln
            rpos += ln
        elif op == 1:
            qpos += ln
        elif op == 2:
            rpos += ln
        elif op == 4:
            qpos += ln
    meta[read.query_name] = {"mapq": read.mapping_quality, "start": read.reference_start + 1,
                             "end": read.reference_end, "flag": read.flag}
    for o, p in targets.items():
        if p in span:
            carry[o].add(read.query_name)

cons = consensus_of(f, POS0 - 200, POS0 + 200)
# consensus restricted
for o, p in targets.items():
    cnt = collections.Counter()
    for read in f.fetch(CHROM, p, p + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if not (read.reference_start <= p < read.reference_end):
            continue
        qpos = 0
        rpos = read.reference_start
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                if rpos <= p < rpos + ln:
                    cnt[read.query_sequence[qpos + (p - rpos)].upper()] += 1
                qpos += ln
                rpos += ln
            elif op == 1:
                qpos += ln
            elif op == 2:
                rpos += ln
            elif op == 4:
                qpos += ln
    mc = cnt.most_common(1)[0][0]
    others = {b: n for b, n in cnt.items() if b != mc}
    names = set()
    for read in f.fetch(CHROM, p, p + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if not (read.reference_start <= p < read.reference_end):
            continue
        qpos = 0
        rpos = read.reference_start
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                if rpos <= p < rpos + ln and read.query_sequence[qpos + (p - rpos)].upper() != mc:
                    names.add(read.query_name)
                qpos += ln
                rpos += ln
            elif op == 1:
                qpos += ln
            elif op == 2:
                rpos += ln
            elif op == 4:
                qpos += ln
    print(f"pos {p+1} (offset+{o}) consensus={mc} counts={dict(cnt)}")
    for n in sorted(names):
        m = meta.get(n, {})
        print("   ", n, "mapq", m.get("mapq"), "start", m.get("start"), "end", m.get("end"), "flag", m.get("flag"))

# local profile for the three mates (fresh consensus around mates)
print("\n### mate profiles with LOCAL consensus")
mate_regions = [(97951471, 97951528), (97951484, 97951561), (97951485, 97951612)]
qn = ["K00139:315:HKKFGBBXX:1:1220:16204:19934",
      "K00139:315:HKKFGBBXX:7:2118:3009:15961",
      "K00139:315:HKKFGBBXX:5:2126:18234:32416"]
for (lo, hi), q in zip(mate_regions, qn):
    lc = consensus_of(f, lo - 150, hi + 150)
    for read in f.fetch(CHROM, lo, hi):
        if read.query_name != q or read.is_secondary or read.is_supplementary:
            continue
        qpos = 0
        rpos = read.reference_start
        mm = []
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(ln):
                    if lc.get(rpos + i) and read.query_sequence[qpos + i].upper() != lc[rpos + i]:
                        mm.append((rpos + i - POS0, read.query_sequence[qpos + i].upper(), lc[rpos + i]))
                qpos += ln
                rpos += ln
            elif op == 1:
                mm.append(("ins", ln))
            elif op == 2:
                mm.append(("del", ln))
            elif op == 4:
                qpos += ln
        print(q, "mate", "mapq", read.mapping_quality, "nm", read.get_tag("NM") if read.has_tag("NM") else None,
              "mm_vs_local_consensus:", mm)
f.close()