#!/usr/bin/env python
"""VAR0317 follow-up: decompose NM of the two tumor alt reads (mismatches vs indels),
full-read mismatch positions, mates, and any alt-supporting reads among flagged classes."""
import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr18", 44569721  # 0-based
ALT_QNAMES = {
    "K00139:315:HKKFGBBXX:7:1103:10612:20162",
    "K00139:315:HKKFGBBXX:1:2117:8998:48555",
}

bt = bam_access.open_tumor()
try:
    refseq = bt.get_reference_sequence(CHROM)
except Exception as e:
    refseq = None
    print("no refseq:", repr(e))

def describe(aln, label):
    cig = aln.cigartuples
    ops = "".join(f"{n}{'MIDNSHP=X'[op]}" for op, n in (cig or []))
    qp = aln.query_sequence
    qual = aln.query_qualities
    poss = aln.get_reference_positions(full_length=True)
    mism, indels = [], []
    for i, rp in enumerate(poss):
        if rp is None:
            indels.append(("ins", i))
            continue
        if qp is not None and refseq and rp < len(refseq) and qp[i].upper() != refseq[rp].upper():
            mism.append(dict(ref1=rp + 1, read_base=qp[i].upper(),
                             ref_base=refseq[rp].upper(),
                             bq=(int(qual[i]) if qual is not None else None)))
    # deletion detection: ref-position gaps
    prev = None
    for rp in poss:
        if rp is None:
            continue
        if prev is not None and rp - prev > 1:
            indels.append(("del", prev + 1, rp - prev - 1))
        prev = rp
    out = dict(label=label, qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
               mapq=int(aln.mapping_quality), start=aln.reference_start + 1,
               cigar=ops, qlen=aln.query_length, nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
               mismatches=mism, indel_events=[indels], mates_same_site=[],
               mate_covered_site=aln.get_reference_positions(full_length=True))
    return out

rows = []
for aln in bt.fetch(CHROM, POS0, POS0 + 1):
    if aln.query_name in ALT_QNAMES:
        rows.append(describe(aln, "alt-read"))

# do their mates cover the site? fetch mate region
for r in rows:
    qn = r["qname"]
    start = r["start"]
    for aln in bt.fetch(CHROM, max(0, POS0 - 500), POS0 + 500):
        if aln.query_name == qn and aln.reference_start + 1 != start:
            r["mate_covered_site"] = (aln.get_reference_positions(full_length=True) is not None
                                      and (POS0 + 1) in [p for p in aln.get_reference_positions(full_length=True)])
            r["mate_strand"] = "-" if aln.is_reverse else "+"
            mposs = aln.get_reference_positions(full_length=True)
            base = None
            if mposs and POS0 in mposs:
                i = mposs.index(POS0)
                q = aln.query_sequence
                base = q[i].upper() if q is not None else None
            r["mate_base_at_site"] = base
            r["mate_mapq"] = int(aln.mapping_quality)

# any flagged (dup/qcfail/sec/supp) reads carrying alt at the site?
flagged_alt = []
for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        qp = pr.query_position
        if qp is not None and a.query_sequence and a.query_sequence[qp].upper() == "T":
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                flagged_alt.append((a.query_name,
                                    "dup" if a.is_duplicate else "sec/supp",
                                    int(a.query_qualities[qp]) if a.query_qualities else None))

bt.close()

# ref distribution of base at position: context bases around the site for homopolymer check
bt2 = bam_access.open_tumor()
ctx_lo, ctx_hi = POS0 - 10, POS0 + 11
ctx = {}
for a in bt2.fetch(CHROM, ctx_lo, ctx_hi + 1):
    pass
context_str = refseq[POS0-10:POS0+11] if refseq and len(refseq) > POS0 + 10 else None
bt2.close()

print(json.dumps(dict(
    alt_reads=rows,
    flagged_alt_tumor=flagged_alt,
    context_ref_10bp_flanks=context_str,
), indent=2, default=str))