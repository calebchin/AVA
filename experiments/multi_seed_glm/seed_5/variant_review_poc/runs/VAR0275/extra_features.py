#!/usr/bin/env python
"""Extra derived features for VAR0275 (chr8:112193770 G>C).

Modified-copy analysis (does not touch the shared script):
  1. NM-tag distribution for REF reads in tumor and normal (is NM=1 on alt reads
     *only* the variant base, i.e. alt reads are otherwise clean?).
  2. Local misalignment scan: any indel (I/D/B/N ops) within +/-100bp of the locus
     among reads overlapping the locus -> would point to a context/indel artifact.
  3. MD-tag mismatch profile: positions of mismatches on ref reads within
     +/-30bp -> detects a nearby recurrent mismatch cluster (mapping artefact).
  4. Alt-read local mismatch profile likewise (other mismatches besides the variant).
  5. Alt-read overlap check: forward/reverse mates both carrying the alt (read-pair
     concordance) cannot exceed fragment count; count distinct QNAMEs among alt reads.
Read-only: uses bam_access open_tumor() / open_normal().
"""
import json
import os
import sys
from collections import Counter

import pysam

WORK = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr8", 112193770, "G", "C"
POS0 = POS1 - 1
FLANK = 100


def cigar_indel(aln):
    if aln.cigartuples is None:
        return []
    hits = []
    rpos = aln.reference_start
    qpos = 0
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            rpos += l; qpos += l
        elif op == 1:
            if abs(rpos - POS0) <= FLANK:
                hits.append(("I", l, rpos))
            qpos += l
        elif op in (2, 3):
            if abs(rpos - POS0) <= FLANK:
                hits.append(("D" if op == 2 else "N", l, rpos))
            rpos += l
        elif op == 4:
            qpos += l
        elif op in (5, 6):
            pass
    return hits


def md_or_nm(aln):
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    try:
        nm = int(aln.get_tag("NM"))
    except KeyError:
        nm = None
    return md, nm


def scan(bam, label, out):
    reads = []
    for aln in bam.fetch(CHROM, POS0 - 1, POS0 + 2):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        qpos = None
        for qp, rp in aln.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
            if rp is not None and rp > POS0:
                break
        if qpos is None:
            continue
        base = aln.query_sequence[qpos].upper() if aln.query_sequence else None
        is_alt = base == ALT
        md, nm = md_or_nm(aln)
        reads.append(dict(
            qname=aln.query_name, base=base, is_alt=is_alt, is_rev=aln.is_reverse,
            mapq=aln.mapping_quality, nm=nm, md=md,
            indels=cigar_indel(aln),
            start=aln.reference_start,
        ))
    ref_reads = [r for r in reads if r["base"] == REF]
    alt_reads = [r for r in reads if r["is_alt"]]
    other_reads = [r for r in reads if not r["is_alt"] and r["base"] != REF]

    summary = dict(
        sample=label,
        n_reads_overlapping=len(reads),
        n_ref=len(ref_reads), n_alt=len(alt_reads), n_other=len(other_reads),
        other_bases=Counter(r["base"] for r in other_reads),
        ref_nm_hist=Counter(r["nm"] for r in ref_reads),
        alt_nm_hist=Counter(r["nm"] for r in alt_reads),
        ref_reads_with_indel_near=sum(1 for r in ref_reads if r["indels"]),
        alt_reads_with_indel_near=sum(1 for r in alt_reads if r["indels"]),
        indel_events=list({(t, l, p) for r in reads for (t, l, p) in r["indels"]}),
        alt_distinct_qnames=len({r["qname"] for r in alt_reads}),
        alt_n=len(alt_reads),
        alt_strands=Counter("rev" if r["is_rev"] else "fwd" for r in alt_reads),
        alt_md_tags=Counter(r["md"] for r in alt_reads),
        ref_md_tags=Counter(r["md"] for r in ref_reads).most_common(8),
    )
    out[label] = summary
    return summary


def md_near_locus(aln, md, window=30):
    """Mismatch (ref-pos, alt-base) pairs within window of locus; dels reported as '^...'."""
    res = []
    rpos = aln.reference_start
    import re
    i = 0
    for tok in re.findall(r"\d+|\^[ACGTN]+|[ACGTN]", md or ""):
        if tok.isdigit():
            rpos += int(tok); i += int(tok)
        elif tok.startswith("^"):
            if abs((rpos) - POS0) <= window:
                res.append((rpos, "del:" + tok))
            rpos += len(tok) - 1
            i += len(tok) - 1
        else:
            if abs(rpos - POS0) <= window:
                res.append((rpos, tok))
            rpos += 1; i += 1
    return res


def scan2(bam, label):
    per_read = []
    for aln in bam.fetch(CHROM, POS0 - 1, POS0 + 2):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        qpos = None
        for qp, rp in aln.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
            if rp is not None and rp > POS0:
                break
        if qpos is None:
            continue
        base = aln.query_sequence[qpos].upper()
        if not aln.has_tag("MD"):
            continue
        mm = md_near_locus(aln, aln.get_tag("MD"))
        per_read.append((base, mm, aln.query_name, aln.is_reverse))
    ref_mm = [mm for base, mm, _, _ in per_read if base == REF and mm]
    alt_mm = [(q, mm) for base, mm, q, _ in per_read if base == ALT and mm]
    other = [(base, q, mm) for base, mm, q, _ in per_read if base != REF and base != ALT]
    return dict(
        sample=label,
        n_with_md=len(per_read),
        ref_reads_with_near_mm=len(ref_mm),
        ref_mm_detail=ref_mm[:10],
        alt_reads_with_other_near_mm=sum(1 for q, mm in alt_mm
                                         if any(p != POS0 for p, _ in mm)),
        alt_mm_detail=[(q, mm) for q, mm in alt_mm][:10],
        other_reads=other[:10],
    )


def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        try:
            s = scan(bam, name, out)
            s["md_scan"] = scan2(bam, name)
        finally:
            bam.close()
    path = os.path.join(WORK, "extra_features.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2, default=lambda o: dict(o) if isinstance(o, Counter) else str(o))
    print(json.dumps(out, indent=2, default=lambda o: dict(o) if isinstance(o, Counter) else str(o)))


if __name__ == "__main__":
    main()