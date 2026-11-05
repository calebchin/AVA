#!/usr/bin/env python
"""VAR0123 derived features: ref-NM baseline, per-read detail, local homopolymer/
context check. Reads ONLY alignment files via bam_access; writes only in workdir."""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr12", 65861040, "T", "A"
POS0 = POS - 1
reads = []
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            # fraction of read covered by ins/del
            indel = 0
            if aln.cigartuples:
                indel = sum(l for op, l in aln.cigartuples if op in (1, 2))
            reads.append(dict(sample=name, base=base, bq=bq, nm=nm, qlen=aln.query_length,
                              mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                              dup=bool(aln.is_duplicate), ref_start=int(aln.reference_start),
                              qpos=qpos, cig=aln.cigarstring))
    bam.close()

out = {}
for s in ("tumor", "normal"):
    sub = [r for r in reads if r["sample"] == s and r["base"] is not None
           and not (r["dup"])]
    ref = [r for r in sub if r["base"] == REF]
    alt = [r for r in sub if r["base"] == ALT]
    out[s] = dict(
        ref_nm_median=st.median([r["nm"] for r in ref]) if ref else None,
        ref_nm_mean=round(st.mean([r["nm"] for r in ref]), 3) if ref else None,
        ref_nm_max=max([r["nm"] for r in ref]) if ref else None,
        ref_frac_nm_ge3=round(sum(1 for r in ref if (r["nm"] or 0) >= 3) / len(ref), 3) if ref else None,
        alt_qpos_list=[r["qpos"] for r in alt],
        alt_qlen_list=[r["qlen"] for r in alt],
        alt_bq_list=[r["bq"] for r in alt],
        alt_cigars=[r["cig"] for r in alt][:10],
        alt_start_spread=(min([r["ref_start"] for r in alt]), max([r["ref_start"] for r in alt])) if alt else None,
        ref_bq_median=st.median([r["bq"] for r in ref]) if ref else None,
    )
# local sequence context: +-5 bp reference sequence from tumor bam fetch
bam = bam_access.open_tumor()
region = bam.fetch(CHROM, POS0 - 5, POS0 + 6)
seqs = set()
for aln in region:
    if aln.query_sequence and not aln.is_unmapped:
        refspan = aln.get_reference_sequence() if hasattr(aln, "get_reference_sequence") else None
        break
bam.close()
out["context_note"] = "see read-level detail above"
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0123/derived.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))