#!/usr/bin/env python
"""Focused probe 2 for VAR0160: per-read mismatch grouping in +/-10bp window."""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 26774289, "C", "T"
POS0 = POS1 - 1
W = 10

def get_nm(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None

def probe(bam):
    cols = []
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        snap = []
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            qlen = a.query_length or len(a.query_sequence or "")
            snap.append(dict(base=a.query_sequence[qp].upper(),
                             bq=int(a.query_qualities[qp]),
                             mapq=int(a.mapping_quality), rev=a.is_reverse,
                             start=int(a.reference_start), qlen=qlen, qpos=qp,
                             qname=a.query_name, nm=get_nm(a), cig=a.cigarstring))
        cols.append(dict(pos=rp, reads=snap))

    majority = {}
    for c in cols:
        cnt = {}
        for r in c["reads"]:
            cnt[r["base"]] = cnt.get(r["base"], 0) + 1
        majority[c["pos"]] = max(cnt, key=cnt.get)

    # read-centric view: identity key = (qname, start, rev) should appear once per column
    reads = {}
    for c in cols:
        rp = c["pos"]
        exp = majority.get(rp)
        for r in c["reads"]:
            key = (r["qname"], r["start"], r["rev"])
            d = min(r["qpos"], r["qlen"] - 1 - r["qpos"])
            ent = reads.setdefault(key, dict(qname=r["qname"], start=r["start"], rev=r["rev"],
                                             mapq=r["mapq"], nm=r["nm"], cig=r["cig"],
                                             qlen=r["qlen"], span=set(), mis=[], locus=None))
            ent["span"].add(rp)
            if rp == POS0:
                ent["locus"] = dict(base=r["base"], bq=r["bq"], qpos=r["qpos"], enddist=d)
            if r["base"] is not None and exp is not None and r["base"] != exp:
                ent["mis"].append(dict(rel=rp - POS0, base=r["base"], exp=exp, bq=r["bq"],
                                       enddist=d))
    ents = list(reads.values())
    alt_ents = [e for e in ents if e["locus"] and e["locus"]["base"] == ALT]
    ref_ents = [e for e in ents if e["locus"] and e["locus"]["base"] == REF]
    # mismatches excluding locus
    for e in ents:
        e["mis_nonlocus"] = [m for m in e["mis"] if m["rel"] != 0]
    out = dict(alt_ents=[dict(e, span=sorted(e["span"])) for e in alt_ents],
               n_ref_reads=len(ref_ents),
               ref_reads_with_mm=sum(1 for e in ref_ents if e["mis_nonlocus"]),
               ref_mm_nonlocus_total=sum(len(e["mis_nonlocus"]) for e in ref_ents),
               nonlocus_mm_bqs=sorted(m["bq"] for e in ref_ents for m in e["mis_nonlocus"]),
               nonlocus_mm_by_rel={},
               nonlocus_mm_by_enddist={},
               ref_enddist_of_reads=sorted(min(e["locus"]["qpos"], e["qlen"]-1-e["locus"]["qpos"]) for e in ref_ents),
               )
    for e in ref_ents:
        for m in e["mis_nonlocus"]:
            out["nonlocus_mm_by_rel"][m["rel"]] = out["nonlocus_mm_by_rel"].get(m["rel"], 0) + 1
            k = min(m["enddist"], 31) // 5 * 5
            out["nonlocus_mm_by_enddist"][k] = out["nonlocus_mm_by_enddist"].get(k, 0) + 1
    out["nonlocus_mm_by_rel"] = dict(sorted(out["nonlocus_mm_by_rel"].items()))
    out["nonlocus_mm_by_enddist"] = dict(sorted(out["nonlocus_mm_by_enddist"].items()))
    return out

def main():
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    t = probe(bt); bt.close()
    n = probe(bn); bn.close()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe2_out.json")
    json.dump({"tumor": t, "normal": n}, open(out_path, "w"), indent=2)
    for s, d in (("TUMOR", t), ("NORMAL", n)):
        print(f"== {s}: ref reads {d['n_ref_reads']}, ref reads w/ non-locus mm {d['ref_reads_with_mm']}, total non-locus mm {d['ref_mm_nonlocus_total']}")
        print("   nonlocus mm by rel:", d["nonlocus_mm_by_rel"])
        print("   nonlocus mm BQs:", d["nonlocus_mm_bqs"])
        print("   nonlocus mm by enddist bin:", d["nonlocus_mm_by_enddist"])
        for e in d["alt_ents"]:
            print("   ALT read", e["qname"], "start", e["start"], "rev", e["rev"], "mapq", e["mapq"],
                  "nm", e["nm"], "locus", e["locus"], "mis_nonlocus", e["mis_nonlocus"])
    print("full:", out_path)

main()