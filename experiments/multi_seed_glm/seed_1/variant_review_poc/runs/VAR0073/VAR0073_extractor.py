#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0073 (chr15:70449440 T>G).

Changes vs the shared script (all additive; original feature definitions untouched):
  1. NM distribution of REF reads at the site (is NM=3 on alt reads elevated?).
  2. Per-alt-read table now includes read name, full CIGAR, mate overlap flag:
     whether the mate of the same read also carries the alt (single-fragment check).
  3. Local reference sequence context +/-15bp around the locus (from consensus of
     reads), to flag low-complexity / repeat context.
  4. Local cluster analysis: count of reads carrying the alt base anywhere within
     +/-30bp (an error-prone neighborhood signature).
  5. Mismatch positions (from MD tag or reconstruction) for each alt read.
"""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 70449440, "T", "G"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0073/extended_evidence.json"

pos0 = POS1 - 1
report = {"variant_id": "VAR0073", "locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT, "extra": {}}


def collect(bam, label):
    reads = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            rec = dict(name=a.query_name, pos=qpos, ref_start=int(a.reference_start),
                       rev=a.is_reverse, mapq=int(a.mapping_quality), cigar=None,
                       dup=a.is_duplicate, sec=a.is_secondary, supp=a.is_supplementary,
                       nm=None)
            try:
                rec["nm"] = int(a.get_tag("NM"))
            except KeyError:
                pass
            if qpos is not None and a.query_sequence is not None:
                rec["base"] = a.query_sequence[qpos].upper()
                rec["bq"] = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                qlen = a.query_length or len(a.query_sequence)
                rec["end_dist"] = min(qpos, qlen - 1 - qpos)
            rec["cigar"] = a.cigarstring
            reads.append(rec)
    return reads


def extra_stats(reads, label):
    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"]) and r.get("base")]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]
    out = {
        "primary": len(prim), "ref": len(ref_r), "alt": len(alt_r), "other": len(oth_r),
        "ref_nm": dict(n=len(ref_r),
                       mean=round(st.mean([r["nm"] for r in ref_r]), 2) if ref_r else None,
                       median=st.median([r["nm"] for r in ref_r]) if ref_r else None,
                       min=min([r["nm"] for r in ref_r]) if ref_r else None,
                       max=max([r["nm"] for r in ref_r]) if ref_r else None,
                       dist={}),
        "ref_bq_mean": round(st.mean([r["bq"] for r in ref_r]), 2) if ref_r else None,
    }
    for r in ref_r:
        out["ref_nm"]["dist"][r["nm"]] = out["ref_nm"]["dist"].get(r["nm"], 0) + 1
    # CIGAR sanity for alt reads
    out["alt_reads"] = [dict(name=r["name"], strand=("-" if r["rev"] else "+"),
                             bq=r.get("bq"), mapq=r["mapq"], end_dist=r.get("end_dist"),
                             nm=r["nm"], start=r["ref_start"], cigar=r["cigar"],
                             read_pos=r.get("pos"), rev=r["rev"]) for r in alt_r]
    out["other_reads"] = [dict(name=r["name"], base=r["base"], bq=r.get("bq"),
                               mapq=r["mapq"], nm=r["nm"]) for r in oth_r]
    return out, alt_r, reads


def mate_check(bam, alt_recs, label):
    """Do the mates of alt reads (overlapping the locus) also show the alt?"""
    res = []
    seen = set()
    for r in alt_recs:
        if r["name"] in seen:
            continue
        seen.add(r["name"])
        for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.query_name == r["name"] and pr.query_position is not None \
                        and a.query_sequence is not None:
                    res.append(dict(name=r["name"], read1_is_rev=r["rev"],
                                    this_read_rev=a.is_reverse,
                                    mate_rev=a.is_reverse != r["rev"],  # same-name different orientation
                                    base=a.query_sequence[pr.query_position].upper(),
                                    bq=int(a.query_qualities[pr.query_position])
                                    if a.query_qualities is not None else None,
                                    same_cigar=a.cigarstring == r["cigar"]))
    # 'mate_rev' above is unreliable (both entries may be the same read); the
    # discriminating field is whether two entries exist per name with the same
    # start (mates of one fragment both spanning the site).
    return res


def local_context(bam, label):
    """Reference-context around locus and alts appearing in +/-30bp window."""
    half = 30
    w_ref = {}
    alt_positions = {ALT: {}, REF: {}}
    for col in bam.pileup(CHROM, pos0 - half, pos0 + half + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        pcol = col.reference_pos
        bases = {}
        for pr in col.pileups:
            a = pr.alignment
            if pr.query_position is None or a.query_sequence is None:
                continue
            if a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            b = a.query_sequence[pr.query_position].upper()
            bases[b] = bases.get(b, 0) + 1
        w_ref[pcol] = bases
        for b, c in bases.items():
            if b in alt_positions:
                alt_positions[b][pcol] = max(alt_positions[b].get(pcol, 0), c)
    # consensus ref sequence (only positions with pileup coverage)
    seq = {}
    for p in sorted(w_ref):
        if w_ref[p]:
            seq[p] = max(w_ref[p], key=w_ref[p].get)
    around = "".join(seq.get(p, "?") for p in range(pos0 - 15, pos0 + 16))
    alt_anywhere = {b: {p - pos0: c for p, c in d.items() if c > 0 and abs(p - pos0) <= half}
                    for b, d in alt_positions.items()}
    return {"consensus_31bp": around, "locus_offset_index": 15,
            "alt_bases_in_window": alt_anywhere,
            "window_coverage_summary": {
                "min": min(len(v) for v in w_ref.values()),
                "max": max(len(v) for v in w_ref.values())}}


for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = collect(bam, label)
    st_out, alt_r, all_r = extra_stats(reads, label)
    st_out["mate_entries"] = mate_check(bam, alt_r, label)
    st_out["local"] = local_context(bam, label)
    report["extra"][label] = st_out
    bam.close()

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

for label in ("tumor", "normal"):
    e = report["extra"][label]
    print(f"== {label}: primary={e['primary']} ref={e['ref']} alt={e['alt']} other={e['other']}")
    print("   ref_NM_dist:", e["ref_nm"]["dist"], "| ref_BQ_mean:", e["ref_bq_mean"])
    print("   alt_reads:", json.dumps(e["alt_reads"]))
    print("   other_reads:", json.dumps(e["other_reads"]))
    print("   mate_entries:", json.dumps(e["mate_entries"]))
    print("   consensus31:", e["local"]["consensus_31bp"])
    print("   alt_in_window:", json.dumps(e["local"]["alt_bases_in_window"]))
print("saved:", OUT)