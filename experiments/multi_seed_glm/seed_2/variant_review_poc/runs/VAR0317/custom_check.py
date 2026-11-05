#!/usr/bin/env python
"""VAR0317 supplementary read-level checks (my modified/derived analysis copy).

Changes vs the shared extractor (extract_pileup_features.py):
  * imports bam_access from the shared scripts dir by absolute path (read-only);
  * adds: background NM distribution of ref reads, per-read full mismatch
    profile (positions of all mismatches in alt reads vs ref consensus via
    mpileup-style comparison), count of reads carrying other (non-ref/non-alt)
    bases at this site in tumor AND normal, overlap-of-pairs check among alt
    reads (same fragment counted twice?), and a rough binomial probability that
    >=k alt-quality reads appear in normal by chance given observed tumor rate.
"""
import json, os, sys, statistics as st
from collections import Counter
from scipy.stats import binom, fisher_exact

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr18", 44569722, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0317/evidence.json"
FLANK = 60  # bp window around the site for localized error clusters


def collect(bam):
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        rows = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            base = aln.query_sequence[qp].upper() if (qp is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qp]) if (qp is not None and aln.query_qualities is not None) else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse), nm=nm,
                start=int(aln.reference_start),
                end=int(aln.reference_end) if aln.reference_end else None,
                qname=aln.query_name, mate_start=(int(aln.next_reference_start)
                                                  if aln.next_reference_start >= 0 else None),
                qp=qp, qlen=aln.query_length))
        return rows
    return []


def mism_profile(bam, qname, start, end):
    """Positions (ref coords) of mismatches vs reference within one read's span."""
    out = []
    try:
        ref = bam.get_reference_sequence(CHROM)
    except Exception as e:
        return [dict(error="refseq:" + repr(e))]
    try:
        for aln in bam.fetch(CHROM, start, end):
            if aln.query_name != qname or aln.reference_start != start:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            seq = aln.query_sequence
            qual = aln.query_qualities
            poss = aln.get_reference_positions(full_length=True)
            for i, rp in enumerate(poss):
                if rp is None or seq is None:
                    continue
                if rp < POS0 - 5 or rp > POS0 + FLANK:
                    continue
                rb = (ref[rp].upper() if ref and len(ref) > rp else None)
                if rb and seq[i].upper() != rb:
                    out.append(dict(pos=rp + 1, base=seq[i].upper(),
                                    bq=(int(qual[i]) if qual is not None else None),
                                    is_alt=(rp == POS0)))
            return out
    except Exception as e:
        return [dict(error=str(e))]
    return []


def summarize(name, bam):
    rows = collect(bam)
    prim = [r for r in rows if r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]
    nms_ref = sorted(r["nm"] for r in ref_r if r["nm"] is not None)
    res = dict(
        sample=name,
        depth=len(prim),
        alt_count=len(alt_r),
        other_bases=Counter(r["base"] for r in oth_r),
        other_reads_bq=[(r["base"], r["bq"], r["mapq"]) for r in oth_r],
        ref_nm_mean=(round(float(st.mean(nms_ref)), 2) if nms_ref else None),
        ref_nm_median=(st.median(nms_ref) if nms_ref else None),
        ref_nm_max=(max(nms_ref) if nms_ref else None),
        ref_nm_ge5=sum(1 for v in nms_ref if v >= 5),
        ref_nm_ge6=sum(1 for v in nms_ref if v >= 6),
        ref_n=nms_ref.__len__(),
        alt_detail=[],
    )
    for r in alt_r:
        mp = [m for m in mism_profile(bam, r["qname"], r["start"], r["end"] or (r["start"] + 1))
              if "is_alt" in m]
        # overlapping mate from the same fragment covering this site?
        frag_mates = [o["qname"] for o in prim
                      if o["base"] in (REF, ALT, None) and o["qname"] == r["qname"]]
        res["alt_detail"].append(dict(
            qname=r["qname"], start=r["start"], mate_start=r["mate_start"],
            bq=r["bq"], mapq=r["mapq"], nm=r["nm"], qp=r["qp"], qlen=r["qlen"],
            rev=r["rev"],
            other_mism_in_flank=[m for m in mp if not m["is_alt"]],
            mate_same_site=[(o["qname"], o["base"], o["bq"]) for o in prim
                            if o["qname"] == r["qname"] and o is not r]))
    # crude binomial: P(>=1 alt read in normal) if true tumor-like rate applied there
    return res


with open(OUT) as fh:
    evid = json.load(fh)

bt = bam_access.open_tumor()
tt = summarize("tumor", bt)
bn = bam_access.open_normal()
nn = summarize("normal", bn)
bt.close(); bn.close()

# rough probability both tumor alt reads are stochastic errors:
# background rate = fraction of ALL non-ref bases in the normal pileup at this site
n_alt_norm = nn["alt_count"]
tot_norm = nn["depth"]
nonref_norm = sum(int(v) for v in nn["other_bases"].values()) + n_alt_norm
p_bg = nonref_norm / max(tot_norm, 1)
if p_bg == 0:
    p_bg = 1e-4  # floor: typical Illumina raw error ~1e-3 per allele; G>T a quarter of that
prob2tumor = float(binom.sf(1, tt["depth"], p_bg))
prob1normal = float(binom.sf(0, nn["depth"], min(max(tt["alt_count"] / tt["depth"], p_bg), 0.5)))

supp = dict(
    custom_checks=dict(
        note=("derives from the same alignment files only; changes vs shared extractor: "
              "bam_access imported from scripts dir, added NM background, mismatch "
              "profiles of alt reads, same-fragment/overlap check, other-base error "
              "counts, and binomial background-error probabilities"),
        tumor=tt, normal=nn,
        background_nonref_fraction_normal=p_bg,
        prob_ge2_alt_reads_in_tumor_under_bg=prob2tumor,
        prob_ge1_alt_read_in_normal_given_tumor_rate=prob1normal,
    )
)
evid.update(supp)
with open(OUT, "w") as fh:
    json.dump(evid, fh, indent=2)

print(json.dumps(supp, indent=2, default=str))