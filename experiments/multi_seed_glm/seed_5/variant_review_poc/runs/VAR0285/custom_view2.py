#!/usr/bin/env python
"""Second follow-up view for VAR0285: cycle-resolved BQ profile at the site,
NM detail per read, and overlap of alt fragments."""
import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 45648588, "G", "A"
POS0 = POS1 - 1


def rows_at(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            out.append(dict(qname=aln.query_name, base=aln.query_sequence[qpos].upper(),
                            bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
                            cycle=qpos, qlen=len(aln.query_sequence), nm=nm,
                            mq=aln.mapping_quality, rev=aln.is_reverse,
                            dup=aln.is_duplicate, sec=aln.is_secondary or aln.is_supplementary,
                            start=int(aln.reference_start)))
    return out


report = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = rows_at(bam)
    bam.close()
    prim = [r for r in rows if not r["dup"] and not r["sec"]]
    ref_rows = [r for r in prim if r["base"] == REF]
    alt_rows = [r for r in prim if r["base"] == ALT]
    # BQ-vs-cycle profile for ref reads
    late_ref_bq = [r["bq"] for r in ref_rows if r["cycle"] >= 45]
    report[label] = dict(
        ref_n=len(ref_rows), alt_n=len(alt_rows),
        ref_cycle_mean=sum(r["cycle"] for r in ref_rows) / max(1, len(ref_rows)),
        ref_bq_min=min(r["bq"] for r in ref_rows) if ref_rows else None,
        ref_bq_of_late_reads=sorted(late_ref_bq, reverse=True),
        late_ref_bq_lte32=sum(1 for b in late_ref_bq if b <= 32),
        ref_qlen_set=sorted({r["qlen"] for r in ref_rows}),
        alt_qlen_set=sorted({r["qlen"] for r in alt_rows}),
        alt_detail=sorted((dict(qn=r["qname"], bq=r["bq"], cycle=r["cycle"],
                               qlen=r["qlen"], nm=r["nm"], rev=r["rev"], start=r["start"])
                           for r in alt_rows), key=lambda d: d["start"]))
print(json.dumps(report, indent=2))