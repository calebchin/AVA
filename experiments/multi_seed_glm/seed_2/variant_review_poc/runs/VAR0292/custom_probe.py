#!/usr/bin/env python
"""Custom read-level probe for VAR0292 (my own modified copy, not the shared script).
(a) mate-read base at the locus for every fragment carrying ALT in tumor;
(b) NM distribution of ref vs alt reads;
(c) other mismatches near the locus on alt reads (within +/-10bp);
(d) full per-alt-read detail.
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr14", 105771432, "T", "C"
POS0 = POS1 - 1
REFB = 0x54  # not used


def base_at(aln, pos0):
    seq = aln.query_sequence
    if seq is None:
        return None
    for q, r in aln.get_aligned_pairs():
        if r == pos0:
            return seq[q].upper() if (q is not None) else None
    return None


def qual_at(aln, pos0):
    q = aln.get_aligned_pairs()
    quals = aln.query_qualities
    if quals is None:
        return None
    for qp, rp in q:
        if rp == pos0:
            return int(quals[qp]) if qp is not None else None
    return None


def nm_of(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None


def mismatches_vs_position(aln):
    """list of (refpos, readbase) where read base != reference within read"""
    out = []
    refseqs = aln.get_reference_sequence() if hasattr(aln, "get_reference_sequence") else None
    for qp, rp in aln.get_aligned_pairs(matchs_only=False):
        if qp is None or rp is None:
            continue
        b = aln.query_sequence[qp].upper()
        r = aln.get_reference_sequence()[rp - aln.reference_start] if refseqs else None
        if r and b != r.upper():
            out.append((rp + 1, b, r.upper()))
    return out


def probe(bam, name):
    res = {"sample": name}
    cov = [a for a in bam.fetch(CHROM, POS0, POS1)]
    ref_nms = []
    alt_rows = []
    frag_alts = {}
    for aln in cov:
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        b = base_at(aln, POS0)
        if b == ALT:
            frag_alts.setdefault(aln.query_name, []).append(aln)
            alt_rows.append(aln)
        elif b == REF:
            n = nm_of(aln)
            if n is not None:
                ref_nms.append(n)
    res["ref_nm_median"] = st.median(ref_nms) if ref_nms else None
    res["ref_nm_mean"] = round(st.mean(ref_nms), 3) if ref_nms else None
    res["ref_nm_ge3"] = sum(1 for v in ref_nms if v >= 3)

    res["alt_reads"] = []
    for aln in alt_rows:
        row = {
            "qname": aln.query_name,
            "read1": aln.is_read1,
            "rev": aln.is_reverse,
            "mapq": aln.mapping_quality,
            "nm": nm_of(aln),
            "cigar": aln.cigarstring,
            "start1": aln.reference_start + 1,
            "end1": aln.reference_end,
            "proper_pair": aln.is_proper_pair,
            "mate_ref_start": aln.next_reference_start + 1 if aln.next_reference_start > 0 else None,
        }
        # find mate in file window
        mate = None
        m0 = aln.next_reference_start
        if aln.is_paired and m0 >= 0:
            for m in bam.fetch(CHROM, max(0, m0 - 100), m0 + 2000):
                if m.query_name == aln.query_name and m.is_read1 != aln.is_read1:
                    mb = base_at(m, POS0)
                    mq = m.mapping_quality
                    if m.reference_start <= POS0 < (m.reference_end or 0):
                        row["mate_covers_locus"] = True
                        row["mate_base"] = mb
                        row["mate_bq"] = qual_at(m, POS0)
                        row["mate_rev"] = m.is_reverse
                    row["mate_overlaps_locus_window"] = (m.reference_end or 0) > POS0 and m.reference_start <= POS0
        res["alt_reads"].append(row)
    # fragment-level: for each fragment with an alt base, does the OTHER read cover locus, and what base?
    return res


out = {"tumor": probe(bam_access.open_tumor(), "tumor"),
       "normal": probe(bam_access.open_normal(), "normal")}
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_probe_out.json"), "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))