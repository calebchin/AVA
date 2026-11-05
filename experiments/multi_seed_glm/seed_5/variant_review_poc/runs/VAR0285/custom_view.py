#!/usr/bin/env python
"""Custom read-level follow-up for VAR0285 (my copy, not the shared script).

Extra features I wanted beyond the standard extractor:
  1. read lengths of alt vs ref tumor reads
  2. mate-pair concordance: for each tumor fragment with an alt read at the locus,
     does the MATE also cover the locus and support alt/ref?  (molecular confirmation)
  3. local sequence context around the variant base from a spanning read
     (homopolymer / G-after-A / A-tail failure-prone contexts)
  4. cycle position (0-based from read start) of the alt base within each read
  5. same checks in the normal over ALL reads (any latent A carrier)
Run with -I from anywhere; writes JSON to my own run directory only.
"""
import json, os, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 45648588, "G", "A"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0285/evidence.json"


def fragments_with_support(bam):
    """Return per-read records at the locus + mate info via a second pass over mates."""
    recs = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(qname=aln.query_name, read1=aln.is_read1, rev=aln.is_reverse,
                       mapq=aln.mapping_quality, start=int(aln.reference_start),
                       end=int(aln.reference_end) if aln.reference_end else None,
                       del_at_site=(qpos is None))
            rec["base"] = None
            rec["bq"] = None
            rec["cycle"] = None
            rec["qlen"] = None
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    rec["bq"] = int(aln.query_qualities[qpos])
                q0, q1 = aln.query_alignment_start, aln.query_alignment_end
                rec["cycle"] = qpos
                rec["qlen"] = (aln.query_alignment_end - aln.query_alignment_start) or len(aln.query_sequence)
            rec["mate_pos"] = aln.next_reference_start
            rec["mate_strand"] = bool(aln.mate_is_reverse) if aln.is_paired else None
            recs[aln.query_name + ("#1" if aln.is_read1 else "#2")] = rec
    return recs


def context_of_site(bam):
    """Local sequence +-10bp around the variant from one spanning read."""
    ctx = None
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=10, min_base_quality=0):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or qpos < 10 or qpos + 11 > len(aln.query_sequence):
                continue
            ctx = aln.query_sequence[qpos - 10: qpos + 11].upper()
            break
        if ctx:
            break
    return ctx


report = {}
for name, opener in (("tumor", bam_access.open_normal), ("tumor", bam_access.open_tumor)):
    pass

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    recs = fragments_with_support(bam)
    ctx = context_of_site(bam)
    # group by fragment (qname)
    frags = {}
    for r in recs.values():
        frags.setdefault(r["qname"], []).append(r)
    alt_frag_mate_info = []
    for qn, rs in frags.items():
        alt_reads = [r for r in rs if r["base"] == ALT and not r["del_at_site"]]
        if not alt_reads:
            continue
        mates = [r for r in rs if r is not alt_reads[0]]
        mate_bases = [m["base"] for m in mates]
        alt_frag_mate_info.append(dict(qname=qn, alt_reads=len(alt_reads),
                                       mates_covering=len(mates), mate_bases=mate_bases,
                                       cycles=[r["cycle"] for r in alt_reads],
                                       bqs=[r["bq"] for r in alt_reads]))
    base_counts = {}
    for r in recs.values():
        if r["del_at_site"]:
            b = "DEL"
        else:
            b = r["base"] or "N"
        base_counts[b] = base_counts.get(b, 0) + 1
    cov = len(recs)
    report[label] = dict(site_base_counts=base_counts, reads_at_site=cov,
                         n_fragments=len(frags), context=ctx,
                         alt_fragments=alt_frag_mate_info)
    bam.close()

with open(os.path.join(os.path.dirname(OUT), "evidence.json")) as f:
    ev = json.load(f)
ev["custom_extract"] = report
with open(OUT, "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(report, indent=2))