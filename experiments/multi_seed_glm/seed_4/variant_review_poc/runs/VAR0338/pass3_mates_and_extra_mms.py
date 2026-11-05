"""VAR0338 pass 3: (a) mismatch profile of the MATES of the three alt fragments,
(b) per-position non-consensus counts at the sites of the alt reads' extra
mismatches, in tumor and normal, (c) MAPQ distribution context."""
import sys, json, collections, statistics

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0 = "chr7", 97951035 - 1
W = 200

ALT_QNAMES = {
    "K00139:315:HKKFGBBXX:5:2126:18234:32416": 97951485,
    "K00139:315:HKKFGBBXX:7:2118:3009:15961": 97951484,
    "K00139:315:HKKFGBBXX:1:1220:16204:19934": 97951471,
}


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
    return {p: c.most_common(1)[0][0] for p, c in counts.items() if len(c) >= 3}


def profile(f, consensus, lo, hi, want_qnames=None, tag=""):
    rows = []
    for read in f.fetch(CHROM, lo, hi):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        q = read.query_name
        if want_qnames is not None and q not in want_qnames:
            continue
        if read.reference_start > lo + 1 or read.reference_end < lo - 1:
            pass
        d = []
        qpos = 0
        rpos = read.reference_start
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                for i in range(ln):
                    c = consensus.get(rpos + i)
                    if c and read.query_sequence[qpos + i].upper() != c:
                        d.append((rpos + i - POS0, read.query_sequence[qpos + i].upper(), c))
                qpos += ln
                rpos += ln
            elif op == 1:
                d.append(("ins", ln, rpos - POS0))
            elif op == 2:
                d.append(("del", ln, rpos - POS0))
            elif op == 4:
                d.append(("softclip", ln))
                qpos += ln
        rows.append({"qname": q, "flag": read.flag, "mapq": read.mapping_quality,
                     "start": read.reference_start + 1, "end": read.reference_end,
                     "mm": d, "nm": read.get_tag("NM") if read.has_tag("NM") else None})
    return rows


ft = open_tumor()
cons_t = consensus_of(ft, POS0 - W, POS0 + W)
fnt = open_normal()
cons_n = consensus_of(fnt, POS0 - W, POS0 + W)

print("### MATES of alt fragments (tumor)")
for r in profile(ft, cons_t, 97951400, 97951600, want_qnames=set(ALT_QNAMES)):
    print(json.dumps(r, default=str))

# how common are the 'extra' mismatch bases among ALL tumor reads at site vicinity?
extra_positions = [POS0 + 1, POS0 + 49, POS0 + 57]  # 0-based offsets from POS0
print("\n### non-consensus read counts at extra positions (tumor, +-1bp window)")
allrows_t = profile(ft, cons_t, POS0 - 2, POS0 + 70)
for off in [0, 1, 49, 57]:
    p = POS0 + off
    tot = 0
    nonc = collections.Counter()
    for read in ft.fetch(CHROM, p, p + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.reference_start > p or read.reference_end <= p:
            continue
        qpos = 0
        rpos = read.reference_start
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                if rpos <= p < rpos + ln:
                    tot += 1
                    b = read.query_sequence[qpos + (p - rpos)].upper()
                    if b != cons_t.get(p, "?"):
                        nonc[b] += 1
                qpos += ln
                rpos += ln
            elif op == 1:
                qpos += ln
            elif op == 2:
                rpos += ln
            elif op == 4:
                qpos += ln
    print(f"pos {p+1} (offset+{off}) consensus={cons_t.get(p)} total={tot} nonconsensus={dict(nonc)}")

print("\n### normal at site and extra positions")
for off in [0, 1, 49, 57]:
    p = POS0 + off
    tot = 0
    nonc = collections.Counter()
    cn = cons_n.get(p, "?")
    for read in fnt.fetch(CHROM, p, p + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.reference_start > p or read.reference_end <= p:
            continue
        qpos = 0
        rpos = read.reference_start
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                if rpos <= p < rpos + ln:
                    tot += 1
                    b = read.query_sequence[qpos + (p - rpos)].upper()
                    if b != cn:
                        nonc[b] += 1
                qpos += ln
                rpos += ln
            elif op == 1:
                qpos += ln
            elif op == 2:
                rpos += ln
            elif op == 4:
                qpos += ln
    print(f"pos {p+1} consensus={cn} total={tot} nonconsensus={dict(nonc)}")

# MAPQ histogram tumor site
print("\n### tumor site MAPQ histogram")
mq = collections.Counter()
for r in allrows_t:
    mq[r["mapq"]] += 1
print(sorted(mq.items()))

# do any other reads besides the 3 alt reads show A at +1 etc.? (already shown above)
ft.close()
fnt.close()