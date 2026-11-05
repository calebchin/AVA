"""VAR0317 extra read-level analysis. NOTE: this venv's pysam returns
cigartuples entries as (op, length) instead of pysam's usual (length, op);
walk cigar accordingly."""
import sys, json
import statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM = "chr18"
POS1 = 44569722          # 1-based candidate locus
POS0 = POS1 - 1          # 0-based
REF, ALT = "G", "T"
CIG_M = {0, 7, 8}
W = 60                   # window half-width for consensus scan


def qpos_for(a, refp):
    """Query offset aligned to reference position refp (0-based). None if not covered."""
    off = refp - a.reference_start
    if off < 0 or a.reference_end is None or off >= (a.reference_end - a.reference_start):
        return None
    q = 0
    for entry in (a.cigartuples or []):
        op, ln = entry[0], entry[1]   # (op, length) in this venv
        if op in CIG_M:
            if off < ln:
                return q + off
            off -= ln
            q += ln
        elif op == 4:
            q += ln
        elif op in (1, 2, 3):
            if op == 1:
                q += ln
                q += 0
            else:
                if off < ln:
                    return None
                off -= ln
    return q if off >= 0 else None


def base_at(a, refp):
    """(base, bq) at reference position refp, else None."""
    q = qpos_for(a, refp)
    if q is None or a.query_sequence is None:
        return None
    if q >= len(a.query_sequence):
        return None
    bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
    return (a.query_sequence[q].upper(), bq)


def gather(bam):
    return [a for a in bam.fetch(CHROM, POS0 - W, POS0 + W + 1)
            if not (a.is_secondary or a.is_supplementary or a.is_duplicate)]


def consensus_and_counts(reads, refp):
    """Return (consensus_base, {base: [ (read, bq) ]}) at refp using all reads covering it."""
    per = defaultdict(list)
    for a in reads:
        b = base_at(a, refp)
        if b:
            per[b[0]].append((a, b[1]))
    if not per:
        return None, per
    cons = max(per.items(), key=lambda kv: len(kv[1]))[0]
    return cons, per


out = {}
for sample, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    reads = gather(bam)
    at_site = []
    for a in reads:
        b = base_at(a, POS0)
        if b is None:
            continue
        r = dict(qname=a.query_name, rev=a.is_reverse, mapq=int(a.mapping_quality),
                 base=b[0], bq=b[1],
                 start=int(a.reference_start), end=int(a.reference_end),
                 first=a.is_read1, mate_ref=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
                 tlen=int(a.template_length), cigar=a.cigarstring,
                 length=len(a.query_sequence) if a.query_sequence else None)
        try:
            r["nm"] = int(a.get_tag("NM"))
        except Exception:
            r["nm"] = None
        q = qpos_for(a, POS0)
        r["offset_from_left"] = q
        r["offset_from_right"] = (r["length"] - 1 - q) if (q is not None and r["length"]) else None
        at_site.append(r)

    ref_r = [r for r in at_site if r["base"] == REF]
    alt_r = [r for r in at_site if r["base"] == ALT]
    oth_r = [r for r in at_site if r["base"] not in (REF, ALT)]
    nms = [x["nm"] for x in ref_r if x["nm"] is not None]
    nm_stats = {}
    if nms:
        ns = sorted(nms)
        nm_stats = dict(mean=round(st.mean(ns), 2), median=st.median(ns), max=max(ns),
                        p75=ns[int(0.75 * len(ns)) - 1], p90=ns[int(0.9 * len(ns)) - 1] if len(ns) >= 10 else None,
                        frac_ge5=round(sum(1 for x in ns if x >= 5) / len(ns), 3),
                        frac_ge6=round(sum(1 for x in ns if x >= 6) / len(ns), 3))

    # ------- window consensus scan (pseudo-ref from majority base) -------
    scan = []
    for p in range(POS0 - W, POS0 + W + 1):
        cons, per = consensus_and_counts(reads, p)
        if cons is None:
            continue
        tot = sum(len(v) for v in per.values())
        noncons = tot - len(per.get(cons, []))
        noncons_fwd = sum(1 for a, _ in per.get("__na", []))
        # split non-consensus by strand
        nf = nr = 0
        for base, lst in per.items():
            if base == cons:
                continue
            for a, _ in lst:
                if a.is_reverse:
                    nr += 1
                else:
                    nf += 1
        scan.append(dict(pos=p + 1, cons=cons, noncons=noncons, cov=tot, noncons_fwd=nf, noncons_rev=nr))
    out[sample] = dict(
        depth=len(at_site), n_ref=len(ref_r), n_alt=len(alt_r), n_other=len(oth_r),
        other_reads=oth_r,
        ref_nm=nm_stats,
        ref_nm_sorted=[x for x in sorted(nms)],
        alt_reads=alt_r,
        scan=scan,
        alt_offset_profile=[dict(qname=r["qname"], offL=r["offset_from_left"], offR=r["offset_from_right"]) for r in alt_r],
    )

# ---- per-read mismatch profile of the tumor alt reads over the window ----
bt = bam_access.open_tumor()
readsT = gather(bt)
consensus = {}
for p in range(POS0 - W, POS0 + W + 1):
    cons, _ = consensus_and_counts(readsT, p)
    consensus[p] = cons

detail = []
for a in readsT:
    b = base_at(a, POS0)
    if b is None or b[0] != ALT:
        continue
    mism = []
    for p in range(a.reference_start, a.reference_end):
        if p < POS0 - W or p > POS0 + W:
            continue
        x = base_at(a, p)
        if x is None:
            continue
        base, bq = x
        if consensus.get(p) is None:
            continue
        if base != consensus[p]:
            mism.append(dict(pos=p + 1, readb=base, cons=consensus[p], bq=bq, is_candidate=(p == POS0)))
    # only include positions with consensus differing from the read; filter to
    # positions where the alt read is the ONLY differing read (private errors)
    private = [m for m in mism if m["pos"] != POS1]
    detail.append(dict(qname=a.query_name, mismatches=mism))

# count support for each mismatch position among all reads (is the alt read alone?)
priv_info = []
for d in detail:
    for m in d["mismatches"]:
        p0 = m["pos"] - 1
        cons, per = consensus_and_counts(readsT, p0)
        n_diff = sum(len(v) for b, v in per.items() if b != cons) if cons else None
        m["consensus"] = cons
        m["reads_differing"] = n_diff
    priv_info.append(d)

out["tumor"]["alt_read_mismatch_profiles"] = priv_info

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0317/extra_analysis.json", "w") as f:
    json.dump(out, f, indent=1)

# compact printout
for s in ("tumor", "normal"):
    d = out[s]
    print(f"== {s}: depth={d['depth']} ref={d['n_ref']} alt={d['n_alt']} other={d['n_other']}")
    print("  ref NM stats:", d["ref_nm"])
    if d["n_alt"]:
        for r in d["alt_reads"]:
            print(f"  ALT read {r['qname']} rev={r['rev']} mapq={r['mapq']} bq={r['bq']} nm={r['nm']} offL={r['offset_from_left']} offR={r['offset_from_right']} start={r['start']} mate={r['mate_ref']} tlen={r['tlen']} first={r['first']} cigar={r['cigar']}")
    if d["other_reads"]:
        for r in d["other_reads"][:10]:
            print("  OTHER:", r)
    # window positions with mismatches
    hot = [s2 for s2 in d["scan"] if s2["noncons"] > 0]
    print(f"  window positions with any non-consensus base: {len(hot)} / {len(d['scan'])}")
    for s2 in hot[:40]:
        print(f"    {s2['pos']} cons={s2['cons']} diff={s2['noncons']} cov={s2['cov']} fwd={s2['noncons_fwd']} rev={s2['noncons_rev']}")
print("== tumor alt-read mismatch profiles (window +-60) ==")
for d in priv_info:
    print(" ", d["qname"])
    for m in d["mismatches"]:
        print(f"    pos={m['pos']} read={m['readb']} cons={m['consensus']} bq={m['bq']} differing_reads={m['reads_differing']} candidate={m['is_candidate']}")