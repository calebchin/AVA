#!/usr/bin/env python
"""Custom read-level views for VAR0092 chr11:108864493 G>T (blind, reads only)."""
import json, statistics as st, sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr11", 108864493 - 1, "G", "T"
readlen_w = []

def collect(bam, label):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            rec = dict(
                name=aln.query_name, is_rev=bool(aln.is_reverse),
                mapq=int(aln.mapping_quality),
                seq_len=len(aln.query_sequence),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                start=int(aln.query_alignment_start), end=int(aln.query_alignment_end),
                cig=aln.cigarstring,
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                base=aln.query_sequence[qpos].upper(),
                bq=(int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None),
                qpos=qpos,
                # quality neighborhood around the variant base
                qwin=[int(aln.query_qualities[i]) for i in range(max(0, qpos-5), min(len(aln.query_sequence), qpos+6))]
                     if aln.query_qualities is not None else None,
                # bases in a small window around variant base (context)
                cwin=aln.query_sequence[max(0,qpos-5):min(len(aln.query_sequence),qpos+6)].upper(),
            )
            out.append(rec)
    return out

tum = collect(bam_access.open_tumor(), "tumor")
nor = collect(bam_access.open_normal(), "normal")

def summarize(recs):
    alts = [r for r in recs if r["base"] == ALT]
    refs = [r for r in recs if r["base"] == REF]
    res = {"n_alt": len(alts), "n_ref": len(refs)}
    if alts:
        res["alt_detail"] = [{k: r[k] for k in ("name","is_rev","mapq","bq","nm","seq_len","qpos","start","end","ref_start","cig","qwin","cwin")} for r in alts]
    if refs:
        res["ref_nm_median"] = st.median([r["nm"] for r in refs if r["nm"] is not None])
        res["ref_nm_dist"] = {str(k): v for k, v in sorted(__import__("collections").Counter(r["nm"] for r in refs if r["nm"] is not None).items())}
        res["ref_start_qpos"] = st.median([r["start"] for r in refs])
        res["ref_end_qpos_med"] = st.median([r["end"] for r in refs])
        res["ref_seq_len_median"] = st.median([r["seq_len"] for r in refs])
        res["ref_bq_median"] = st.median([r["bq"] for r in refs if r["bq"] is not None])
    return res

rt = summarize(tum)
rn = summarize(nor)
print("TUMOR:", json.dumps(rt, indent=1)[:6000])
print("NORMAL: n_alt=%d n_ref=%d" % (rn["n_alt"], rn["n_ref"]))
if "ref_nm_dist" in rn: print("NORMAL ref NM dist:", rn.get("ref_nm_dist"))