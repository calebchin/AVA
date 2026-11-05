#!/usr/bin/env python
"""Supplementary read-level features for VAR0331 chr7:153045105 C>T.

Custom additions beyond the shared extractor (all derived from the two BAMs only):
  1. NM distribution of REF reads (is the alt read's NM=6 unusual?)
  2. Full per-read detail of every alt read (cigar, mismatches, mate, HP context)
  3. Local background non-ref mismatch burden in a +/-60bp window (is this site noisy?)
  4. Alt allele (or any mismatch) co-occurrence: does the alt read also carry other mismatches?
  5. Mate-pair corroboration for the alt fragment.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 153045105, "C", "T"
POS0 = POS1 - 1
W = 60  # window for background


def nm_of(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None


def detail(a, qpos):
    """Per-read detail: cigar, mismatch positions vs ref, base/qual context."""
    mtags = {}
    for t in ("NM", "MD", "RG"):
        try:
            mtags[t] = a.get_tag(t)
        except KeyError:
            pass
    seq = a.query_sequence
    quals = a.query_qualities
    mism = []
    # ref positions of mismatches via get_aligned_pairs (no seq comparison needed beyond NM)
    try:
        pairs = a.get_aligned_pairs(with_seq=True)
        for q, r, s in pairs:
            if q is not None and r is not None and s is not None and s.islower():
                mism.append(dict(qpos=q, ref=r + 1, refbase=s.upper(),
                                 readbase=seq[q].upper() if seq else None,
                                 bq=int(quals[q]) if quals else None))
    except Exception as e:
        mism = ["err:" + str(e)]
    return dict(qname=a.query_name, flag=a.flag, cigar=a.cigarstring,
                mapq=int(a.mapping_quality), len=len(seq) if seq else None,
                qpos=qpos, ref_start=int(a.reference_start) + 1,
                mate_ref=(int(a.next_reference_start) + 1 if a.next_reference_start >= 0 else None),
                mate_rev=bool(a.is_reverse),
                tlen=a.template_length, tags=mtags, mismatches=mism)


out = {}

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # ---- pileup at site ----
    ref_reads, alt_reads, other = [], [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = a.query_sequence[qpos].upper()
            rec = dict(base=base, nm=nm_of(a), mapq=int(a.mapping_quality),
                       bq=int(a.query_qualities[qpos]) if a.query_qualities else None,
                       rev=bool(a.is_reverse), aln=a, qpos=qpos)
            if base == REF:
                ref_reads.append(rec)
            elif base == ALT:
                alt_reads.append(rec)
            else:
                other.append(rec)

    ref_nms = sorted(r["nm"] for r in ref_reads if r["nm"] is not None)
    quals = [r["bq"] for r in ref_reads]
    out[tag + "_ref_nm"] = dict(n=len(ref_nms), median=st.median(ref_nms) if ref_nms else None,
                                p90=ref_nms[int(0.9 * len(ref_nms))] if ref_nms else None,
                                max=ref_nms[-1] if ref_nms else None,
                                frac_nm_ge6=round(sum(1 for n in ref_nms if n >= 6) / len(ref_nms), 4) if ref_nms else None)
    out[tag + "_ref_bq_at_site"] = dict(median=st.median(quals), frac_lt20=round(sum(1 for q in quals if q < 20) / len(quals), 4))

    out[tag + "_alt_detail"] = [detail(r["aln"], r["qpos"]) for r in alt_reads]
    out[tag + "_other_detail"] = [dict(base=r["base"], nm=r["nm"], mapq=r["mapq"],
                                       bq=r["bq"], rev=r["rev"],
                                       ref_start=int(r["aln"].reference_start) + 1) for r in other]
    out[tag + "_alt_mapq_distinct"] = sorted({r["mapq"] for r in alt_reads})

    # ---- background: non-ref bases across +/-60 window (primary reads) ----
    # approximate: count per base per read via pileup columns
    het_sites = []
    tot_nonref = 0
    tot_obs = 0
    per_site = {}
    start0, end0 = POS0 - W, POS0 + W
    for col in bam.pileup(CHROM, start0, end0, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p0 = col.reference_pos
        if abs(p0 - POS0) <= 2:  # exclude focal site +/-2
            continue
        nb = 0
        nobs = 0
        seen = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            b = a.query_sequence[qpos].upper()
            nobs += 1
            if b != REF and p0 != POS0:
                nb += 1
                seen.setdefault(b, []).append(int(a.mapping_quality))
        tot_nonref += nb
        tot_obs += nobs
        if nb:
            per_site[p0 + 1] = {b: [len(v), sorted(set(v))] for b, v in seen.items()}
    out[tag + "_background"] = dict(window_bp=W, nonref_obs=tot_nonref, total_obs=tot_obs,
                                    nonref_rate=round(tot_nonref / tot_obs, 5) if tot_obs else None,
                                    per_site=per_site)
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0331/evidence_extra.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

# compact print
for k, v in out.items():
    if k.endswith("_alt_detail"):
        print(f"== ALT READ DETAIL ({tag if False else k}) ==")
        for d in v:
            print(json.dumps(d, default=str)[:2000])
    elif k.endswith("_background"):
        print(f"== {k}: nonref_rate={v['nonref_rate']} nonref_obs={v['nonref_obs']}/{v['total_obs']} "
              f"n_noisy_sites={len(v['per_site'])}")
        for s, d in sorted(v["per_site"].items(), key=lambda x: -sum(c for c, _ in x[1].values()))[:8]:
            print(f"   {s}: {d}")
        print()
    else:
        s = json.dumps(v, default=str)
        print(f"== {k}: {s[:400]}")