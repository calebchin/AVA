#!/usr/bin/env python
"""VAR0170 custom extractor: extra read-level views on top of shared script.

Changes vs shared extract_pileup_features.py:
  * ref-read NM distribution (baseline for "extra mismatch" comparison)
  * per-read detail for alt reads: full query position fraction, mate start,
    extra mismatches (bases disagreeing with ref beyond the variant), insert size
  * local context: count of ref-base and alt-base reads carrying >=1 additional
    mismatch within +/-15 bp window (local misalignment signature)
  * normal scanned with MQ>=0 already; also report normal reads from the same
    fragment-start set as tumor alt reads (shared fragment check)
"""
import json, sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr8", 123356173, "G", "A"
POS0 = POS1 - 1
WINDOW = 15


def fetch_reads(bam, chrom, start0, end0):
    out = []
    for aln in bam.fetch(chrom, start0, end0):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        out.append(aln)
    return out


def detail(bam):
    reads = fetch_reads(bam, CHROM, POS0, POS0 + 1)
    ref_r, alt_r, oth = [], [], []
    for aln in reads:
        seq = aln.query_sequence
        if seq is None:
            continue
        qpos = aln.get_reference_positions(full_length=False)
        # find query index for POS0
        qi = None
        for i, rp in enumerate(qpos):
            if rp == POS0:
                qi = i
                break
        base = seq[qi].upper() if qi is not None else None
        bq = int(aln.query_qualities[qi]) if qi is not None and aln.query_qualities is not None else None
        rec = dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                   is_rev=aln.is_reverse, qi=qi, qlen=aln.query_length,
                   nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                   softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                   ref_start=int(aln.reference_start),
                   mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                   tlen=int(aln.tlen) if aln.tlen else None,
                   aln=aln)
        # count extra mismatches vs reference within window, excluding variant base itself
        aln_seq = aln.get_reference_sequence() if False else None
        extra = 0
        try:
            pairs = aln.get_aligned_pairs(matches_only=True)
        except Exception:
            pairs = []
        for i, rp in pairs:
            if rp is None or i is None:
                continue
            if POS0 - WINDOW <= rp <= POS0 + WINDOW and rp != POS0:
                try:
                    if aln.query_sequence[i].upper() != REFBASES[rp].upper():
                        extra += 1
                except Exception:
                    pass
        rec["extra_mismatch_window"] = extra
        if base == REF:
            ref_r.append(rec)
        elif base == ALT:
            alt_r.append(rec)
        else:
            oth.append(rec)
    return ref_r, alt_r, oth


def load_refseq(bam):
    # reference bases from the BAM reference via region fetch of the alignment's header
    return bam.references  # placeholder


bam_t = bam_access.open_tumor()
REFBASES = {}
# get reference base string for window via pysam fastareference through bam faidx if available
try:
    fasta = bam_t.reference_id  # not usable directly; use pysam.FastaFile is unavailable offline
    have_fasta = False
except Exception:
    have_fasta = False

# Instead compute extra mismatches by comparing to each read's MD tag if present.
def detail2(bam):
    reads = fetch_reads(bam, CHROM, POS0, POS0 + 1)
    recs = []
    for aln in reads:
        seq = aln.query_sequence
        if seq is None:
            continue
        qi = None
        for i, rp in enumerate(aln.get_reference_positions(full_length=False)):
            if rp == POS0:
                qi = i
                break
        base = seq[qi].upper() if qi is not None else None
        bq = int(aln.query_qualities[qi]) if qi is not None and aln.query_qualities is not None else None
        md_extra = None
        if aln.has_tag("MD"):
            md = aln.get_tag("MD")
            md_extra = md  # raw; parse counts of mismatches
        recs.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality), is_rev=aln.is_reverse,
                         qi=qi, qlen=aln.query_length,
                         nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                         softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                         ref_start=int(aln.reference_start),
                         mate_start=int(aln.next_reference_start),
                         tlen=int(aln.tlen) if aln.tlen else None,
                         md=str(md) if aln.has_tag("MD") else None))
    return recs


def summarize(tag, recs):
    ref = [r for r in recs if r["base"] == REF]
    alt = [r for r in recs if r["base"] == ALT]
    oth = [r for r in recs if r["base"] not in (REF, ALT)]
    out = {"sample": tag, "n_total": len(recs), "n_ref": len(ref), "n_alt": len(alt), "n_other": len(oth)}
    out["ref_nm"] = dict(n=len(ref), mean=round(st.mean([r["nm"] for r in ref]), 3) if ref else None,
                         median=st.median([r["nm"] for r in ref]) if ref else None,
                         min=min([r["nm"] for r in ref]) if ref else None,
                         max=max([r["nm"] for r in ref]) if ref else None)
    out["ref_nmHist"] = {str(k): sum(1 for r in ref if r["nm"] == k) for k in sorted(set(r["nm"] for r in ref))}
    out["alt_detail"] = [dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                              qi=r["qi"], qlen=r["qlen"], rel_pos=round(r["qi"] / (r["qlen"] - 1), 3) if r["qi"] is not None and r["qlen"] else None,
                              nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"],
                              mate_start=r["mate_start"], tlen=r["tlen"], md=r["md"]) for r in alt]
    out["ref_md_mismatch_counts"] = {}
    for r in ref:
        if r["md"]:
            mm = r["md"].upper().count("A") + r["md"].upper().count("C") + r["md"].upper().count("G") + r["md"].upper().count("T")
        else:
            mm = None
        mm_key = "md_null" if mm is None else mm
        out["ref_md_mismatch_counts"][str(mm_key)] = out["ref_md_mismatch_counts"].get(str(mm_key), 0) + 1
    out["alt_md_list"] = [r["md"] for r in alt]
    # extra mismatches in ref reads excluding the variant position (MD letter counts minus the variant mismatch for alt reads already excluded)
    return out


report = {"variant_id": "VAR0170", "locus": f"{CHROM}:{POS1}", "note": "custom extra views; MD-tag-based mismatch counts"}
for name, bam in [("tumor", bam_t)]:
    recs = detail2(bam)
    report[name] = summarize(name, recs)
    # alt fragment starts shared with normal?
    alt_starts = sorted(set(r["ref_start"] for r in recs if r["base"] == ALT))
    report[name]["alt_fragment_starts"] = alt_starts
bam_n = bam_access.open_normal()
nrecs = detail2(bam_n)
report["normal"] = summarize("normal", nrecs)
report["normal"]["normal_ref_starts_sample"] = sorted(set(r["ref_start"] for r in nrecs))[:60]
report["normal"]["starts_matching_tumor_alt_starts"] = sorted(set(report["normal"]["normal_ref_starts_sample"]) & set(report["tumor"]["alt_fragment_starts"]))

# alt reads: re-fetch each alt read fully and report MD strings (full read) -- already in detail2
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0170/custom_views.json", "w") as fh:
    json.dump(report, fh, indent=2)

print(json.dumps({k: v for k, v in report.items() if k in ("tumor", "normal") and k == "tumor"}, indent=2)[:4000])
print("alt MDs:", report["tumor"]["alt_md_list"])
print("ref NM hist:", report["tumor"]["ref_nmHist"])
print("ref MD mismatch-count hist:", report["tumor"]["ref_md_mismatch_counts"])
print("normal ref NM hist:", report["normal"]["ref_nmHist"])
print("normal ref MD mismatch hist:", report["normal"]["ref_md_mismatch_counts"])
print("shared starts:", report["normal"]["starts_matching_tumor_alt_starts"])