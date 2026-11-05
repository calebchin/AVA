#!/usr/bin/env python
"""Custom extra-features view for VAR0185 chr5:72430046 T>A.
Copy of extract_pileup_features.py, extended with:
  - ref-read NM distribution (baseline mismatch burden)
  - read length and whether the alt read's ONLY mismatch is the variant itself
    (recomputed NM by walking the alignment vs ref base calls near locus)
  - alt read first-in-pair / mate strand info
  - +/-10bp local window: per-position alt-fraction for any base (local noise /
    neighboring variant context)
Reads only the two alignment files via bam_access.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 72430046, "T", "A"
POS0 = POS1 - 1


def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            rec = dict(qname=a.query_name, base=None, bq=None, mapq=int(a.mapping_quality),
                       rev=bool(a.is_reverse), nm=None, qlen=a.query_length,
                       ref_start=int(a.reference_start), cigar=None, read1=not a.is_read2,
                       proper=a.is_proper_pair, mate_rev=a.mate_is_reverse,
                       mism=None, has_indel=False)
            if qpos is not None and a.query_sequence is not None:
                rec["base"] = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    rec["bq"] = int(a.query_qualities[qpos])
            try:
                rec["nm"] = int(a.get_tag("NM"))
            except KeyError:
                pass
            ref_iv = a.get_reference_positions(full_length=True)
            # count mismatches vs reference in aligned part within read (no MD needed):
            # use NM minus indel ops as approximate SNP mismatch count
            cig = a.cigartuples
            if cig is not None:
                rec["cigar"] = "".join(f"{l}{op}" for op, l in cig)
                inds = sum(l for op, l in cig if op in (1, 2))
                rec["snp_mism"] = (rec["nm"] - inds) if rec["nm"] is not None else None
                rec["has_indel"] = inds > 0
            if qpos is not None and ref_iv and qpos < len(ref_iv) and rec["snp_mism"] is not None:
                # mismatch count excluding the variant site itself
                others = rec["snp_mism"] - (1 if rec["base"] and rec["base"] != REF else 0)
                rec["mism_outside_variant"] = others
            out.append(rec)
    return out


def window(bam, half=10):
    """alt/noise profile for positions POS0-half .. POS0+half (1-based pos shown)."""
    prof = {}
    for col in bam.pileup(CHROM, POS0 - half, POS0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        counts = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
        prof[p + 1] = counts
    return prof


def summarize(recs, tag):
    prim = [r for r in recs if r["base"]]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    nms = [r["nm"] for r in ref_r if r["nm"] is not None]
    res = dict(tag=tag, n_prim=len(prim), ref_n=len(ref_r), alt_n=len(alt_r),
               ref_nm_dist=sorted({n: nms.count(n) for n in set(nms)}.items()) if nms else [],
               ref_NM_median=st.median(nms) if nms else None,
               alt_nm_list=[r["nm"] for r in alt_r],
               alt_snp_mism_list=[r["snp_mism"] for r in alt_r],
               alt_mism_outside_variant=[r.get("mism_outside_variant") for r in alt_r],
               alt_has_indel=sum(1 for r in alt_r if r["has_indel"]),
               alt_read1_frac=round(sum(1 for r in alt_r if r["read1"]) / len(alt_r), 3) if alt_r else None,
               qlen_set=sorted({r["qlen"] for r in prim}),
               alt_ref_starts=sorted({r["ref_start"] for r in alt_r}),
               other_bases={b: sum(1 for r in prim if r["base"] == b)
                            for b in {r["base"] for r in prim} if b not in (REF, ALT)},
               fwd_frac_all=round(sum(1 for r in prim if not r["rev"]) / len(prim), 3) if prim else None)
    print(json.dumps(res, indent=1, default=str))
    return res


res = {"variant_id": "VAR0185", "locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT}
bt = bam_access.open_tumor()
t = collect(bt)
res["tumor_reads"] = summarize(t, "tumor")
res["tumor_window"] = {str(k): v for k, v in window(bt).items()}
bt.close()
bn = bam_access.open_normal()
nrecs = collect(bn)
res["normal_reads"] = summarize(nrecs, "normal")
res["normal_window"] = {str(k): v for k, v in window(bn).items()}
bn.close()

# per-position alt counts in windows (non-ref bases across reads already counted)
out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0185/evidence.json"
with open(out) as fh:
    base = json.load(fh)
base["custom_extra"] = res
with open(out, "w") as fh:
    json.dump(base, fh, indent=2)
print("window tumor :", {p: c for p, c in list(res["tumor_window"].items())})
print("window normal:", {p: c for p, c in list(res["normal_window"].items())})