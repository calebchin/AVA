#!/usr/bin/env python
"""Custom probe for VAR0214 (my copy; not the shared extractor).
Extra views: cycle position of alt base in each alt read, mismatch positions
in alt reads (context/misalignment check), identity of the 'other' base, and
local context of nearby A>T signals among the 6 alt reads' fragments.
"""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 147250336 - 1, "A", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0214/probe_extra.json"
res = {}

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    alt_reads, other_reads, ref_reads = [], [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            rec = dict(
                qpos=qpos, cycle_frac=round(qpos / max(1, (aln.query_length or 100)), 3),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
                mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                qlen=aln.query_length, nm=aln.get_tag("NM"),
                mate_start=int(aln.next_reference_start), name=aln.query_name,
                mate_rev=bool(aln.mate_is_reverse),
            )
            b = aln.query_sequence[qpos].upper()
            if b == ALT:
                rec["mismatch_positions"] = sorted(
                    rp for rp, qb, rb in zip(range(len(aln.query_sequence)), aln.query_sequence,
                                             aln.get_reference_sequence())
                    if qb.upper() != rb.upper())
                alt_reads.append(rec)
            elif b != REF.upper():
                other_reads.append(rec)
            else:
                ref_reads.append(rec)
    bam.close()
    res[tag] = dict(
        alt_reads=alt_reads, other_reads=other_reads[:10],
        n_ref=len(ref_reads),
        alt_cycle_positions=[r["qpos"] for r in alt_reads],
        alt_mate_strand=[("FR" if (not r["rev"] and not r["mate_rev"]) or (r["rev"] and r["mate_rev"])
                          else "RF") for r in alt_reads],
        alt_pair_names=[r["name"] for r in alt_reads],
    )

with open(OUT, "w") as fh:
    import json
    json.dump(res, fh, indent=2)

for tag in ("tumor", "normal"):
    print(f"== {tag} ==")
    print(" alt cycle positions:", res[tag]["alt_cycle_positions"])
    print(" alt read1 strand / mate:", res[tag]["alt_mate_strand"])
    for r in res[tag]["alt_reads"][:40]:
        print("  name=%s qpos=%d bq=%s mq=%d rev=%s nm=%s mism=%s" % (
            r["name"], r["qpos"], r["bq"], r["mapq"], r["rev"], r["nm"], r.get("mismatch_positions")))
    print(" other-base reads:", [(o["name"], o["bq"], o["cycle_frac"]) for o in res[tag]["other_reads"]])