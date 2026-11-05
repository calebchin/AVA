#!/usr/bin/env python
"""Mate/fragment-level check for VAR0111: for each alt read, show ALL alignments
of its qname (both mates) with base, BQ, NM at the site, plus overlapping-fragment
double counting."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 28190249

def site_base(aln):
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return None
    for qp, rp, rb in pairs:
        if rp == POS0:
            if qp is None or aln.query_sequence is None:
                return ("del/skip", None, None, rb)
            return (aln.query_sequence[qp].upper(), int(aln.query_qualities[qp]),
                    int(aln.get_tag("NM")) if aln.has_tag("NM") else None, rb)
    return ("not_spanned", None, None, None)

def run(bam, tag):
    print(f"##### {tag}")
    # collect alignments of qnames that showed alt in pileup
    alt_qnames = set()
    for col in bam.pileup("chr1", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            b = aln.query_sequence[qp].upper() if (qp is not None and aln.query_sequence) else None
            if b == "A":
                alt_qnames.add((aln.query_name, int(aln.reference_start)))
    seen = set()
    for qname, _ in alt_qnames:
        if qname in seen:
            continue
        seen.add(qname)
        for aln in bam.fetch("chr1", POS0 - 200, POS0 + 200):
            if aln.query_name != qname or aln.is_secondary or aln.is_supplementary:
                continue
            base, bq, nm, rb = site_base(aln)
            if not aln.is_reverse:
                span = (int(aln.reference_start), int(aln.reference_end))
            else:
                span = (int(aln.reference_start), int(aln.reference_end))
            print(json.dumps(dict(qname=qname, r1=bool(aln.is_read1) or None,
                                  rev=aln.is_reverse, base=base, bq=bq, nm=nm,
                                  ref_base=rb, ref_start=int(aln.reference_start),
                                  ref_end=int(aln.reference_end),
                                  mate_start=int(aln.next_reference_start),
                                  tlen=int(aln.template_length))))
        print("----")

run(bam_access.open_tumor(), "TUMOR")
run(bam_access.open_normal(), "NORMAL")