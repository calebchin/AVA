"""Background error profile near VAR0284 (my modification of the analysis, not the shared script).
Counts non-consensus bases per position/strand in tumor and normal over +/-150bp,
to see whether 6 C>A alt reads at the locus is far above the local error rate.
"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor

CHROM, POS = "chr2", 42934941
P0 = POS - 1
FLANK = 150


def base_at(read, p0):
    if not (read.reference_start <= p0 < read.reference_end):
        return None
    ref_off = read.reference_start
    qpos = 0
    for op, ln in read.cigartuples or []:
        if op == 0:
            if ref_off <= p0 < ref_off + ln:
                return read.query_sequence[qpos + (p0 - ref_off)]
            ref_off += ln; qpos += ln
        elif op in (2, 3):
            ref_off += ln
        elif op == 1 or op == 4:
            qpos += ln
    return None


def profile(path, sample):
    bf = open_tumor() if sample == "tumor" else None
    if sample == "normal":
        from bam_access import open_normal
        bf = open_normal()
    res = collections.defaultdict(collections.Counter)  # pos+1 -> Counter{(strand, base): n}
    errcnt = collections.defaultdict(collections.Counter)  # pos+1 -> Counter{base: n of non-consensus}
    depth = collections.Counter()
    for r in bf.fetch(CHROM, P0 - FLANK, P0 + FLANK):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        s = "-" if r.is_reverse else "+"
        for p in range(max(r.reference_start, P0 - FLANK), min(r.reference_end, P0 + FLANK)):
            b = base_at(r, p)
            if b:
                depth[p] += 1
                res[p][(s, b)] += 1
    # consensus per position: by BASE (summing across strands), strand reported separately
    table = []
    for p in sorted(res):
        tot = sum(res[p].values())
        basecnt = collections.Counter()
        for (s, b), n in res[p].items():
            basecnt[b] += n
        cons = basecnt.most_common(1)[0][0]
        errs = {}
        for (s, b), n in res[p].items():
            if b != cons:
                errs[f"{s}|{b}"] = errs.get(f"{s}|{b}", 0) + n
        table.append({"pos": p + 1, "cons": cons, "depth": tot,
                      "cons_fwd": res[p].get(("+", cons), 0),
                      "cons_rev": res[p].get(("-", cons), 0),
                      "err": errs})
    bf.close()
    return table


out = {}
for sample in ("tumor", "normal"):
    tab = profile(None, sample)
    # summarize: total error bases, and specifically how many positions have 3+ alt errors
    tot_err = sum(sum(t["err"].values()) for t in tab)
    nonlocus = [t for t in tab if t["pos"] != POS]
    big = [t for t in nonlocus if sum(t["err"].values()) >= 3]
    ca_fw = 0
    for t in nonlocus:
        if t["cons"] == "C":
            ca_fw += t["err"].get("+|A", 0) + t["err"].get("-|A", 0)
    out[sample] = {
        "window": f"{CHROM}:{POS-FLANK}-{POS+FLANK}",
        "total_error_bases": tot_err,
        "total_base_calls": sum(t["depth"] for t in tab),
        "err_rate": round(tot_err / max(1, sum(t["depth"] for t in tab)), 5),
        "positions_with_3plus_errors": [{"pos": t["pos"], "cons": t["cons"], **t["err"]} for t in big],
        "CA_errors_on_fwd_consensus_sites": ca_fw,
        "locus_row": [t for t in tab if t["pos"] == POS],
    }

with open("background_profile.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))