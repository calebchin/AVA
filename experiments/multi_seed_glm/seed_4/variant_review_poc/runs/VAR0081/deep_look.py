#!/usr/bin/env python
"""Custom deep-dive for VAR0081 chr7:105598606 G>T (read-level only)."""
import sys, os, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 105598606, "G", "T"
POS0 = POS - 1

def fetch_region(bam):
    for r in bam.fetch(CHROM, POS0 - 150, POS0 + 150):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail:
            continue
        yield r

def base_at(aln):
    seq = aln.query_sequence
    if seq is None:
        return None, None
    for qp, rp in aln.get_aligned_pairs():
        if rp == POS0 and qp is not None:
            return seq[qp].upper(), (aln.query_qualities[qp] if aln.query_qualities else None)
    return None, None

def mism_positions(aln):
    """reference positions (1-based) of mismatches vs first 150bp windows... just count all mismatches."""
    refm = defaultdict(str)
    return None  # not used

out = {}
for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    name = bam.get_reference_statistics() if False else None
    fwd_alt = []
    all_reads = []
    for r in fetch_region(bam):
        if r.reference_end is None or not (r.reference_start <= POS0 < r.reference_end):
            continue
        b, bq = base_at(r)
        if b is None:
            continue
        all_reads.append(dict(
            b=b, bq=bq, strand="-" if r.is_reverse else "+",
            mapq=r.mapping_quality, start=r.reference_start + 1,
            end=r.reference_end, cig=r.cigarstring, qname=r.query_name,
            mate_ref = (r.next_reference_start + 1), nm=(r.get_tag("NM") if r.has_tag("NM") else None),
        ))
        all_reads[-1]["mate_first_in_window"] = (r.reference_start <= r.next_reference_start + 1 <= POS0 + 150)
        if b == ALT and not r.is_reverse:
            fwd_alt.append(r)
    bam.close()

    alt_reads = [x for x in all_reads if x["b"] == ALT]
    ref_reads = [x for x in all_reads if x["b"] == REF]
    res = {
        "depth": len(all_reads),
        "n_alt": len(alt_reads),
        "n_ref": len(ref_reads),
        "alt_strands": Counter(x["strand"] for x in alt_reads),
        "ref_strands": Counter(x["strand"] for x in ref_reads),
    }
    # mate analysis for alt reads: does the mate overlap? what base does mate have?
    mate_detail = []
    if sample == "tumor" and alt_reads:
        bam2 = bam_access.open_tumor()
        for ar in alt_reads:
            for r in fetch_region(bam2):
                if r.query_name == ar["qname"]:
                    b, bq = base_at(r)
                    if b is not None:  # mate covers site
                        mate_detail.append(dict(qname=ar["qname"], frag_strand=ar["strand"],
                                                mate_strand="-" if r.is_reverse else "+",
                                                mate_base=b, mate_bq=bq,
                                                mate_start=r.reference_start + 1,
                                                mate_mapq=r.mapping_quality))
                        ar["mate_shows"] = dict(base=b, strand="-" if r.is_reverse else "+")
        bam2.close()
    res["alt_mate_detail"] = mate_detail
    res["alt_frag_starts"] = sorted({ar["start"] for ar in alt_reads})
    res["alt_table"] = [dict(qname=x["qname"], start=x["start"], end=x["end"], strand=x["strand"],
                             bq=x["bq"], mapq=x["mapq"], cig=x["cig"], nm=x["nm"],
                             mate_ref=x["mate_ref"], mate_shows=x.get("mate_shows")) for x in alt_reads]
    # fragment-level: group alt reads by query_name prefix (read1 vs read2 same fragment)
    frags = set(x["qname"].split("/")[0] for x in alt_reads)
    res["alt_distinct_qnames"] = len(frags)
    out[sample] = res

print(json.dumps(out, indent=2, default=str))