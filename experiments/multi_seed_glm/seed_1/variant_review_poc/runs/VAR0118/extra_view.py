#!/usr/bin/env python
"""VAR0118 extra read-level views (my modified extractor add-on, derived from VAR0118_extractor.py).

Adds:
  - per-read mismatch pattern for alt reads (offset of every mismatch from the variant base,
    CIGAR-based, so we can see if mismatches cluster -> local misalignment)
  - NM distribution of REF reads (background mismatch level at this site)
  - read lengths and CIGAR of alt reads
  - mate info for alt reads (does the mate cover the site? overlap consistency)
  - per-strand alt VAF among forward reads specifically
"""
import os, sys, collections, json
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 77064413, "G", "A"
POS0 = POS1 - 1
out = {}

def collect(bam, tag):
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            recs.append(pr)
    return recs

def mismatch_offsets(aln, pos0):
    """Offsets (query-space) of mismatches vs ref span; return list of (ref_dist from variant)."""
    res = []
    seq = aln.query_sequence
    quals = aln.query_qualities
    if seq is None or aln.cigartuples is None:
        return None
    qpos = 0
    rpos = aln.reference_start
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):  # M/=/X
            for i in range(l):
                rr = rpos + i
                if seq[qpos + i].upper() != REF.upper():
                    # only call mismatch against read ref base? we don't know truth; use aligner ref base
                    res.append((rr - POS0, qpos + i, int(quals[qpos + i]) if quals else None))
            qpos += l
            rpos += l
        elif op == 1:
            for i in range(l):
                res.append((rpos - POS0, qpos + i, int(quals[qpos + i]) if quals else None, "ins"))
            qpos += l
        elif op == 2:
            for i in range(l):
                res.append((rpos + i - POS0, None, None, "del"))
            rpos += l
        elif op == 4:
            qpos += l
        else:
            rpos += l if op in (6, 3) else 0
            if op == 6:
                rpos += l
    # NOTE: cannot test alt-read mismatches without the true ref seq at each base except via
    # aligner's MD tag which we do not have; so instead report offsets relative to variant of
    # all bases the aligner marked X/8 plus indels. We approximate: for M ops we can't know.
    return res

def view(recs):
    alt_recs = []
    ref_recs = []
    oth = collections.Counter()
    for pr in recs:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if pr.query_position is None:
            continue
        base = aln.query_sequence[pr.query_position].upper()
        if base == ALT:
            alt_recs.append(pr)
        elif base == REF:
            ref_recs.append(pr)
        else:
            oth[base] += 1
    summary = dict(alt=len(alt_recs), ref=len(ref_recs), other=dict(oth))
    # alt read details
    table = []
    for pr in alt_recs:
        aln = pr.alignment
        nm = aln.get_tag("NM") if aln.has_tag("NM") else None
        # count mismatches the aligner already scored: NM includes subs+indels
        table.append(dict(
            strand="-" if aln.is_reverse else "+",
            mapq=int(aln.mapping_quality),
            nm=nm,
            read_len=len(aln.query_sequence),
            cigLen=len(aln.cigartuples),
            ref_start=int(aln.reference_start),
            ref_end=int(aln.reference_end),
            qpos=int(pr.query_position),
            qlen=int(aln.query_length or len(aln.query_sequence)),
            mate_unmapped=bool(aln.mate_is_unmapped),
            mate_pos=int(aln.next_reference_start),
            sa_tag=aln.has_tag("SA"),
            xm=aln.get_tag("XM") if aln.has_tag("XM") else None,
        ))
    summary["alt_table"] = table
    # NM distribution of ref reads
    nms = collections.Counter(aln.get_tag("NM") if aln.has_tag("NM") else None for pr in ref_recs for aln in [pr.alignment])
    mapqs = collections.Counter(int(pr.alignment.mapping_quality) for pr in ref_recs)
    fwd_ref = sum(1 for pr in ref_recs if not pr.alignment.is_reverse)
    rev_ref = len(ref_recs) - fwd_ref
    fwd_alt = sum(1 for pr in alt_recs if not pr.alignment.is_reverse)
    rev_alt = len(alt_recs) - fwd_alt
    summary["ref_nm_hist"] = {str(k): v for k, v in sorted(nms.items(), key=lambda x: (x[0] is None, x[0]))}
    summary["ref_mapq_hist"] = {str(k): v for k, v in sorted(mapqs.items())}
    summary["strand"] = dict(ref_fwd=fwd_ref, ref_rev=rev_ref, alt_fwd=fwd_alt, alt_rev=rev_alt)
    # fraction forward: alt_fwd/(fwd depth)
    fdepth = fwd_ref + fwd_alt
    summary["fwd_depth"] = fdepth
    summary["alt_vaf_on_fwd"] = round(fwd_alt / fdepth, 4) if fdepth else None
    rdepth = rev_ref + rev_alt
    summary["rev_depth"] = rdepth
    summary["alt_vaf_on_rev"] = round(rev_alt / rdepth, 4) if rdepth else None
    return summary

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    recs = collect(bam, tag)
    out[tag] = view(recs)
    bam.close()

outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")
with open(outp, "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))