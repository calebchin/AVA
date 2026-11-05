#!/usr/bin/env python
"""Extended read-level view for VAR0218 chr1:17845756 A>G.
Copied from the shared extractor; additions:
- alt-bearing reads including duplicate-flagged ones (primary vs dup separately)
- read length / cycle position of the alt base (5' vs 3' end clustering)
- NM distribution of REF reads for comparison
- mate coordinates of alt reads (same-fragment detection among identical starts)
- window +/-50bp: reads carrying G>A style mismatches nearby (misalignment/context)
- indels within 10bp of the locus among reads at this site
"""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 17845756, "A", "G"
POS0 = POS1 - 1

def cigarts(a):
    return a.cigartuples or []

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            qlen = a.query_length or (len(a.query_sequence) if a.query_sequence else None)
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(base=base, bq=bq, qpos=qpos, qlen=qlen,
                             nm=nm, mapq=int(a.mapping_quality), rev=bool(a.is_reverse),
                             start=int(a.reference_start), end=int(a.reference_end),
                             mate_start=(a.next_reference_start if a.next_reference_start is not None else None),
                             dup=bool(a.is_duplicate), sec=bool(a.is_secondary),
                             supp=bool(a.is_supplementary), proper=a.is_proper_pair,
                             read1=a.is_read1, read2=a.is_read2,
                             qname=a.query_name,
                             cig=cigarts(a)))
    return rows

def has_indel_near(row):
    # any I/D whose reference span is within 10bp of POS0, from the stored row
    refpos = int(row["start"])
    for op, l in row["cig"]:
        if op in (1, 2):
            if abs(refpos - POS0) <= 10:
                return True
            if op == 2:
                refpos += l
        elif op in (0, 7, 8, 3):
            refpos += l
    return False

# neighboring bases across +/-50bp window (alt-base bleed / context)
def window(bam, w=50):
    per_pos = {}
    for col in bam.pileup(CHROM, POS0 - w, POS0 + w + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if p < POS0 - w or p > POS0 + w:
            continue
        c = {"A": 0, "C": 0, "G": 0, "T": 0}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            qp = pr.query_position
            if qp is not None and a.query_sequence is not None:
                c[a.query_sequence[qp].upper()] += 1
        per_pos[p + 1] = c
    return per_pos

t = bam_access.open_tumor()
tr = collect(t)
wt = window(t)
t.close()
n = bam_access.open_normal()
nr = collect(n)
wn = window(n)
n.close()

out = {"locus": f"{CHROM}:{POS1}"}

def summarize(rows, tag):
    prim = [r for r in rows if not (r["dup"] or r["sec"] or r["supp"])]
    alt_p = [r for r in prim if r["base"] == ALT]
    ref_p = [r for r in prim if r["base"] == REF]
    alt_all = [r for r in rows if r["base"] == ALT]
    fixed = [dict(qname=r["qname"], rev=r["rev"], read1=r["read1"], read2=r["read2"],
                  bq=r["bq"], mapq=r["mapq"], nm=r["nm"], qlen=r["qlen"], qpos=r["qpos"],
                  dist5=r["qpos"], dist3=(r["qlen"] - 1 - r["qpos"]) if (r["qpos"] is not None and r["qlen"]) else None,
                  start=r["start"], end=r["end"], mate_start=r["mate_start"], dup=r["dup"],
                  proper=r["proper"], cigar=str(r["cig"]), indel_near=has_indel_near(r)) for r in alt_all]
    out[tag] = {
        "alt_all_incl_dup_sec": len(alt_all),
        "alt_primary": len(alt_p),
        "alt_dup_flagged": sum(1 for r in alt_all if r["dup"]),
        "alt_sec_supp": sum(1 for r in alt_all if r["sec"] or r["supp"]),
        "ref_nm": [r["nm"] for r in ref_p],
        "alt_read_detail": fixed,
    }

summarize(tr, "tumor")
summarize(nr, "normal")

# neighboring G reads across +/-50bp window in tumor (alt-base bleed / context)
def window(bam, w=50):
    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    per_pos = {}
    for col in bam.pileup(CHROM, POS0 - w, POS0 + w + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if p < POS0 - w or p > POS0 + w:
            continue
        c = {"A": 0, "C": 0, "G": 0, "T": 0}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            qp = pr.query_position
            if qp is not None and a.query_sequence is not None:
                c[a.query_sequence[qp].upper()] += 1
        per_pos[p + 1] = c
    return per_pos

wn_g_ref_positions = [p for p, c in wn.items() if c["G"] > 0 and p != POS1]
out["normal_positions_with_G_within_50bp"] = wn_g_ref_positions[:40]
wt_g_positions = [p for p, c in wt.items() if c["G"] > 0 and p != POS1]
out["tumor_positions_with_G_within_50bp"] = wt_g_positions[:40]

# indel proximity among all tumor reads at the site
tindel = sum(1 for r in tr if has_indel_near(r))
out["tumor_reads_with_indel_within_10bp_of_site"] = tindel

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_ext.json"), "w") as fh:
    json.dump(out, fh, indent=2)

print(json.dumps(out, indent=2)[:6000])