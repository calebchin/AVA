#!/usr/bin/env python
"""Extra diligence checks for VAR0062 chr14:28800268 A>T (retry-safe, remote BAM).

Scratch script (my own, inside my run dir). Uses bam_access to open the two
alignment files and computes:
  1. local sequence context +/-15bp (consensus / low-complexity check)
  2. neighborhood scan +/-50bp: per-position non-ref counts + indel support
     (paralog / neighboring-variant context)
  3. NM distribution of ALL primary reads at the site
  4. alt-read detail: NM, strands, mates, duplicate qnames
"""
import json, sys, os, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr14", 28800268
POS0 = POS1 - 1
FLANK = 50
out = {}


def retry(fn, tries=4):
    last = None
    for i in range(tries):
        try:
            return fn()
        except Exception as e:
            last = e
    raise last


def site_pileups(opener):
    def work():
        bam = opener()
        rows = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                rows.append(pr)
        bam.close()
        return rows
    return retry(work)


def region_context(opener):
    def work():
        bam = opener()
        counts = {}
        for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                              max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
            c = collections.Counter()
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_unmapped:
                    continue
                q = pr.query_position
                if q is None or a.query_sequence is None:
                    c["D"] += 1
                    continue
                c[a.query_sequence[q].upper()] += 1
            counts[col.reference_pos] = c
        bam.close()
        return counts
    return retry(work)


for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    res = {}
    prs = site_pileups(opener)
    # 1 & 2: neighborhood
    cc = region_context(opener)
    nb = []
    for d in range(-FLANK, FLANK + 1):
        p = POS0 + d
        c = cc[p]
        tot = sum(c.values())
        top, n = c.most_common(1)[0]
        nb.append({"rel": d, "pos1": p + 1, "top": top, "top_frac": round(n / tot, 3),
                   "n": tot, "counts": {k: v for k, v in c.items() if v}})
    res["neighborhood"] = nb
    ctx = [e["top"] for e in nb if -15 <= e["rel"] <= 15]
    res["context_15bp"] = "".join(ctx)
    res["messy_columns_rel"] = [{"rel": e["rel"], "top_frac": e["top_frac"], "counts": e["counts"]}
                                for e in nb if e["top_frac"] < 0.95]

    # 3: NM dist at site
    nms = collections.Counter()
    for pr in prs:
        a = pr.alignment
        try:
            nms[int(a.get_tag("NM"))] += 1
        except KeyError:
            nms["NA"] += 1
    res["site_read_NM_dist"] = dict(sorted(nms.items(), key=lambda x: str(x[0])))
    res["site_n"] = len(prs)

    # 4: alt-read detail
    ar = []
    for pr in prs:
        a = pr.alignment
        q = pr.query_position
        if q is None or a.query_sequence is None:
            continue
        if a.query_sequence[q].upper() != "T":
            continue
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        try:
            sa = a.get_tag("SA")
        except KeyError:
            sa = None
        ar.append({"qname": a.query_name, "rev": bool(a.is_reverse), "nm": nm,
                   "bq": int(a.query_qualities[q]) if a.query_qualities else None,
                   "start1": a.reference_start + 1, "mapq": a.mapping_quality,
                   "cigar": a.cigarstring,
                   "mate_start": (a.next_reference_start + 1) if a.next_reference_start else None,
                   "SA": sa})
    res["alt_read_detail"] = ar
    qn = collections.Counter(a["qname"] for a in ar)
    res["alt_dup_qnames"] = {k: v for k, v in qn.items() if v > 1}
    res["alt_n"] = len(ar)
    out[name] = res
    print(f"{name}: site_n={res['site_n']} alt_n={len(ar)} NM_dist={res['site_read_NM_dist']}",
          flush=True)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_checks_out.json"), "w") as f:
    json.dump(out, f, indent=1)
print("context tumor:", out["tumor"]["context_15bp"])
print("context normal:", out["normal"]["context_15bp"])
print("messy tumor cols:", out["tumor"]["messy_columns_rel"])
print("messy normal cols:", out["normal"]["messy_columns_rel"])
print("alt tumor detail:", json.dumps(out["tumor"]["alt_read_detail"], indent=1)[:4000])