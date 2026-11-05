#!/usr/bin/env python
"""VAR0013 follow-up controls:
  * end-dist distribution for REF reads at the locus (tumor+normal) -- is the alt
    reads' near-end placement differential, or just where this fragment set puts the site?
  * read1/read2 composition of alt vs ref reads
  * per-alt-read extra-mismatch positions (via get_aligned_pairs with_seq / MD tag)
  * ref-base BQ percentile context for the alt bases
"""
import json, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 11556735, "T", "C"
POS0 = POS1 - 1

def load(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            base = a.query_sequence[q].upper() if (q is not None and a.query_sequence) else None
            bq = int(a.query_qualities[q]) if (q is not None and a.query_qualities) else None
            qlen = a.infer_query_length() or (len(a.query_sequence) if a.query_sequence else None)
            ed = min(q, qlen - 1 - q) if (q is not None and qlen) else None
            # match-part length from the aligned end
            ed_from_left_aligned = q  # bases into the read (matches part only)
            rows.append(dict(name=a.query_name, base=base, bq=bq, mq=int(a.mapping_quality),
                             rev=a.is_reverse, ed=ed, ed_into=q, qlen=qlen,
                             r1=a.is_read1, r2=a.is_read2, nm=(a.get_tag("NM") if a.has_tag("NM") else None),
                             cig=a.cigarstring))
    return rows

def md_details(a):
    """Extra mismatch positions on the read, using with_seq aligned pairs."""
    out = []
    try:
        for rp, q, rb in a.get_aligned_pairs(with_seq=True):
            if rp is None or q is None:
                continue
            if rb is None:
                continue
            qb = a.query_sequence[q].upper()
            if qb != rb.upper():
                bq = int(a.query_qualities[q]) if a.query_qualities else None
                out.append(dict(refpos=rp + 1, ref=rb.upper(), read=qb, bq=bq,
                                into_read=q, read_len=a.infer_query_length()))
    except Exception as e:
        out.append({"err": str(e)})
    return out

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = load(bam)
    refs = [r for r in rows if r["base"] == REF]
    alts = [r for r in rows if r["base"] == ALT]
    eds = sorted(r["ed"] for r in refs)
    print(f"== {tag}: n_ref={len(refs)} n_alt={len(alts)}")
    print("  ref end_dist sorted:", eds)
    print(f"  ref ed<=30: {sum(1 for e in eds if e <= 30)}/{len(eds)};  ref ed<=10: {sum(1 for e in eds if e <= 10)}")
    into = sorted(r["ed_into"] for r in refs)
    print("  ref 'bases into read' sorted:", into)
    print("  ref readlen set:", sorted({r['qlen'] for r in refs}))
    print("  ref r2 frac:", round(sum(1 for r in refs if r['r2'])/len(refs), 3))
    for r in alts:
        print(f"  ALT: {r['name']} ed={r['ed']} ed_into={r['ed_into']} qlen={r['qlen']} bq={r['bq']} mq={r['mq']} rev={r['rev']} r2={r['r2']} nm={r['nm']} cig={r['cig']}")
        print("       mismatches:", json.dumps(md_details(next(a for a in bam.fetch(CHROM, POS0, POS0+1) if a.query_name == r['name'] and not (a.is_secondary or a.is_supplementary)))))
    print("  alt readlen set:", sorted({r['qlen'] for r in alts}))
    bam.close()