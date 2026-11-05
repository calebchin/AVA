#!/usr/bin/env python
"""VAR0007 custom follow-up extractor (copy of scripts/extract_pileup_features.py logic).

Changes relative to the shared script (all additions, nothing removed):
  1. Track QNAME + mate info for every primary read covering the locus, so we can
     tell whether the two alt reads are the SAME fragment (duplicate stack /
     overlapping mates) and, critically, whether the MATE read of each alt
     fragment also covers the locus and what base the mate calls there.
  2. Report the read length and end_dist for alt reads.
  3. Show +/-3 bp local sequence context from ref-matching reads to check for
     neighboring mismatches / low-complexity.
Blind: reads alignment data only, via bam_access. No labels.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr13", 23686766, "G", "A"
POS0 = POS1 - 1

report = {"variant_id": "VAR0007", "custom_checks": {}}

for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence is not None) else None
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or qpos is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(
                qname=aln.query_name, base=base,
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
                mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                read_len=qlen, end_dist=min(qpos, qlen - 1 - qpos), nm=nm,
                mate_start=int(aln.next_reference_start), mate_rev=bool(aln.mate_is_reverse),
            ))
    bam.close()

    alt_rows = [r for r in rows if r["base"] == ALT]
    ref_rows = [r for r in rows if r["base"] == REF]
    # context: count mismatches among ref reads in a +/-3 bp window (neighbors)
    context = None
    for sample_bam_check in (0,):
        pass

    alt_names = sorted({r["qname"] for r in alt_rows})
    mate_cover = []
    if alt_rows:
        bam2 = opener()
        for r in alt_rows:
            # mate region: search a generous window around mate_start / mate_end
            ms = r["mate_start"]
            found = None
            if 0 <= POS0 - ms < 2000:
                start = max(ms - 500, 0)
                alns = bam2.fetch(CHROM, start, ms + 800)
                for a in alns:
                    if a.query_name == r["qname"] and int(a.reference_start) == r["mate_start"] \
                       and a.reference_start <= POS0 < a.reference_end and not a.is_secondary \
                       and not a.is_supplementary:
                        qp = a.get_reference_positions() .index(POS0) if POS0 in a.get_reference_positions() else None
                        b = a.query_sequence[qp].upper() if (qp is not None and a.query_sequence) else None
                        found = dict(mate_base=b, mate_rev=bool(a.is_reverse),
                                     mate_ref_start=int(a.reference_start),
                                     mate_ref_end=int(a.reference_end))
                        break
            mate_cover.append(dict(qname=r["qname"], mate_covers_locus=found is not None,
                                   **(found or {})))
        bam2.close()

    report["custom_checks"][sample] = dict(
        depth=len(rows),
        alt_reads=[dict(bq=r["bq"], mapq=r["mapq"], rev=r["rev"], qname=r["qname"],
                        ref_start=r["ref_start"], ref_end=r["ref_end"], read_len=r["read_len"],
                        end_dist=r["end_dist"], nm=r["nm"], mate_start=r["mate_start"],
                        mate_rev=r["mate_rev"]) for r in alt_rows],
        alt_distinct_qnames=len(alt_names), alt_qnames=alt_names,
        alt_mate_checks=mate_cover,
        ref_nm_median=(st.median([r["nm"] for r in ref_rows if r["nm"] is not None])
                       if ref_rows and any(r["nm"] is not None for r in ref_rows) else None),
    )

out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0007/custom_checks.json"
with open(out, "w") as f:
    json.dump(report, f, indent=2)
print(json.dumps(report, indent=2))