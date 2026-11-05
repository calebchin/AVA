#!/usr/bin/env python
"""VAR0093 deep dive: fragment/pair identity of alt reads, local misalignment
context (nearby mismatches/indels in a +-60bp window), ref-read NM baseline,
and local MQ/repetitiveness. Read-only use of bam_access."""
import os, sys, json, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 24163947, "G", "T"
POS0 = POS1 - 1
W = 60  # window for local context

def window_fetch(bam):
    return list(bam.fetch(CHROM, POS0 - W, POS0 + W + 1))

def cigarsum(a):
    return dict(collections.Counter(op for op, l in (a.cigartuples or []) for _ in range(0)) or
                {op: sum(l for o, l in a.cigartuples if o == op) for op in set(o for o, _ in (a.cigartuples or []))})

out = {"chrom": CHROM, "pos": POS1, "window": W}

for name, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    s = {"alt_reads": [], "window_reads": 0, "mq_hist": collections.Counter(), "refread_nm": []}
    # pileup at the site
    alt_rids = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            s["mq_hist"][a.mapping_quality // 10 * 10] += 1
            qpos = pr.query_position
            base = a.query_sequence[qpos].upper() if qpos is not None and a.query_sequence else None
            if base is None:
                continue
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            if base == REF or (base != ALT and base is not None):
                s["refread_nm"].append(nm)
            if base == ALT:
                alt_rids.append((a.query_name, a.is_read1, a.is_read2))
                s["alt_reads"].append({
                    "qname": a.query_name, "read1": a.is_read1, "read2": a.is_read2,
                    "rev": a.is_reverse, "mq": a.mapping_quality, "bq": None,
                    "pos": a.reference_start + 1, "end": a.reference_end,
                    "qlen": a.query_length, "cigar": a.cigarstring,
                    "nm": nm, "mapq_ref_mate": None, "mate_pos": a.next_reference_start + 1,
                    "mate_rev": a.mate_is_reverse, "tlen": a.template_length,
                    "proper": a.is_proper_pair, "dup": a.is_duplicate,
                    "seq_at_var": base,
                    "bq_at_var": int(a.query_qualities[qpos]) if a.query_qualities else None,
                    "mismatches": [], "indels": [],
                })
    # window consensus bases from all reads (majority base) as reference proxy
    import collections as _c
    cons = {}
    for rp in range(POS0 - W, POS0 + W + 1):
        bct = _c.Counter()
        for col in bam.pileup(CHROM, rp, rp + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                if pr.query_position is not None and pr.alignment.query_sequence:
                    bct[pr.alignment.query_sequence[pr.query_position].upper()] += 1
        cons[rp] = bct.most_common(1)[0][0] if bct else None
    for ar in s["alt_reads"]:
        for a in window_fetch(bam):
            if a.query_name == ar["qname"] and a.is_read1 == ar["read1"] and not a.is_secondary and not a.is_supplementary:
                if a.query_sequence is None:
                    continue
                mm, ind = [], []
                for op, l in (a.cigartuples or []):
                    if op in (1, 2):  # insertion / deletion
                        ind.append({"op": op, "len": l})
                for qp in range(len(a.query_sequence)):
                    rp = a.reference_start + qp - sum(
                        l2 for o2, l2 in (a.cigartuples or []) if o2 in (2, 3) and a.reference_start + qp > 0)  # naive
                    # do it properly with aligned pairs
                for rp, qp in a.get_aligned_pairs(matches_only=False):
                    if rp is None or qp is None:
                        continue
                    if POS0 - W <= rp <= POS0 + W:
                        rb = cons.get(rp) or "N"
                        qb = a.query_sequence[qp].upper()
                        bq = a.query_qualities[qp] if a.query_qualities else 0
                        if qb != rb:
                            mm.append({"refpos": rp + 1, "ref": rb, "read": qb, "bq": bq,
                                       "is_var": rp == POS0 and qb == ALT})
                ar["mismatches"] = mm
                ar["indels"] = ind
                ar["mq"] = a.mapping_quality
                break
    s["window_reads"] = len(window_fetch(bam))
    s["mq_hist"] = {str(k): v for k, v in sorted(s["mq_hist"].items())}
    import statistics as st
    nms = [x for x in s["refread_nm"] if x is not None]
    s["refread_nm_median"] = st.median(nms) if nms else None
    s["refread_nm_lt3_frac"] = round(sum(1 for x in nms if x < 3) / len(nms), 3) if nms else None
    s["alt_nm_median"] = st.median([r["nm"] for r in s["alt_reads"] if r["nm"] is not None]) if s["alt_reads"] else None
    out[name] = s

# fragment identity check: do the two alt reads belong to the same template (mate overlaps)?
tn = out["tumor"]["alt_reads"]
if len(tn) == 2:
    a, b = tn
    out["fragment_check"] = {
        "same_qname": a["qname"] == b["qname"],
        "same_pair_orientation": (a["read1"], a["read2"]) == (b["read1"], b["read2"]),
        "qnames": [a["qname"], b["qname"]],
        "starts": [a["pos"], b["pos"]],
        "ends": [a["end"], b["end"]],
        "mates_same_pos": a["mate_pos"] == b["mate_pos"],
        "tlen": [a["tlen"], b["tlen"]],
    }

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0093/deep_dive.json", "w") as f:
    json.dump(out, f, indent=1, default=str)

print(json.dumps({k: out[k] for k in ("fragment_check", "tumor", "normal") if k in out},
                 indent=1, default=str)[:9000])