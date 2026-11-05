#!/usr/bin/env python
"""Deep-dive 2 for VAR0081: MD-tag mismatch patterns, read1/read2, local context."""
import sys, json, re
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 105598606, "G", "T"
POS0 = POS - 1

report = {}

for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    # consensus base at each nearby position from high-MQ reads
    col_counts = defaultdict(Counter)
    reads = []
    for r in bam.fetch(CHROM, POS0 - 60, POS0 + 1 + 60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail or r.reference_end is None:
            continue
        md = r.get_tag("MD") if r.has_tag("MD") else None
        reads.append(dict(
            qname=r.query_name, strand="-" if r.is_reverse else "+",
            read1=r.is_read1, read2=r.is_read2, mapq=r.mapping_quality,
            start=r.reference_start + 1, end=r.reference_end,
            covers=r.reference_start <= POS0 < r.reference_end,
            md=md, cig=r.cigarstring, nm=r.get_tag("NM") if r.has_tag("NM") else None,
        ))
        # base identity at each position
        pairs = r.get_aligned_pairs()
        for qp, rp in pairs:
            if rp is None or qp is None:
                continue
            if abs(rp - POS0) <= 40:
                col_counts[rp][(r.query_sequence[qp]).upper()] += 1
    bam.close()

    at_site = [x for x in reads if x["covers"]]
    ref_consensus = {}
    for p, cnt in col_counts.items():
        b, v = cnt.most_common(1)[0]
        ref_consensus[p] = b

    def md_mismatch_positions(md):
        if not md:
            return None
        poss, refpos, i = [], POS0 + 1 - reads[0]["start"] if False else 0, 0
        return md

    # parse MD into per-read mismatch positions relative to ref
    def md_positions(md, start, end):
        if not md:
            return None
        mism = []
        # MD string like "50A24" ; walk along ref coordinates
        p = start
        num = ""
        for ch in md:
            if ch.isdigit():
                num += ch
            else:
                n = int(num) if num else 0
                num = ""
                p += n
                if ch == "^":
                    continue
                mism.append(p)
                p += 1
        return [m for m in mism if start <= m < end]

    site = POS0 + 1
    alt_pats, ref_pats = [], []
    for x in at_site:
        mis = md_positions(x["md"], x["start"], x["end"]) if x["md"] else None
        rec = dict(qname=x["qname"], strand=x["strand"], r1=x["read1"], r2=x["read2"],
                   mapq=x["mapq"], start=x["start"], mism=mis, nm=x["nm"],
                   covers=site in (mis or []))
        # which mismatch is at site, and does it match REF/ALT letters?
        if x["md"]:
            # infer base at site from md? simpler: use md letters only for non-gap
            pass
        if x["start"] is None:
            continue
        (ref_pats if x["strand"] == "+" and not covers else ref_pats) if False else None
        alt_pats.append(rec) if False else None
    # separate: reads covering the site
    cov = []
    for x in at_site:
        mis = (md_positions(x["md"], x["start"], x["end"]) or []) if x["md"] is not None else []
        cov.append(dict(qname=x["qname"], strand=x["strand"], r1=x["read1"], mapq=x["mapq"],
                        start=x["start"], mism=[m - site for m in mis if x["start"] <= m < x["end"]],
                        nm=x["nm"]))
    # count base composition near site from consensus
    ctx = {p - site: dict(col_counts[p]) for p in sorted(col_counts)}
    report[sample] = dict(depth=len(at_site),
                          alt_read1_altread2=Counter(("read1" if x["read1"] else "read2") for x in at_site if x["strand"] == "+"),
                          covering_strands=Counter(x["strand"] for x in at_site),
                          covering_read1r2=Counter(("read1" if x["read1"] else "read2") for x in at_site),
                          mismatch_patterns=[c for c in cov if c["mism"]],
                          consensus_ctx=ctx)

print(json.dumps(report, indent=2, default=str))