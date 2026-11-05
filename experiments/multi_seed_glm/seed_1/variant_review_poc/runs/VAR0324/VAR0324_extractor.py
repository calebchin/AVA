#!/usr/bin/env python
"""Supplemental per-read check for VAR0324 chr9:85626698 G>C.

Copy of the shared extractor's profile logic with additions:
  - NM (mismatch count) distribution for REF reads (the shared tool only
    reports NM for ALT reads; ref-read NM tells us whether the moderate NM
    on alt reads is locus/regional background or alt-read-specific).
  - ref-read end-distance distribution for comparison.
  - 5-neighbour context: counts of other mismatched bases within +/-10 bp
    columns, split by whether the read carries the alt allele (co-occurring
    nearby SNVs suggest a misaligned/segmental-duplical region).
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr9", 85626698, "G", "C"
POS0 = POS1 - 1


def nm_of(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None


def profile(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            base = a.query_sequence[q].upper()
            qlen = a.query_length or len(a.query_sequence)
            end = min(q, qlen - 1 - q)
            rows.append(dict(base=base, nm=nm_of(a), rev=a.is_reverse,
                             end=end, start=int(a.reference_start),
                             dup=a.is_duplicate, sec=a.is_secondary or a.is_supplementary,
                             name=a.query_name))
    rows = [r for r in rows if not (r["dup"] or r["sec"])]
    ref = [r for r in rows if r["base"] == REF]
    alt = [r for r in rows if r["base"] == ALT]
    oth = [r for r in rows if r["base"] not in (REF, ALT)]

    def nm_agg(rs):
        v = [r["nm"] for r in rs if r["nm"] is not None]
        if not v:
            return None
        return dict(n=len(v), mean=round(st.mean(v), 2), median=st.median(v),
                    min=min(v), max=max(v), counts={k: v.count(k) for k in sorted(set(v))})

    out = dict(depth=len(rows), ref=len(ref), alt=len(alt), other=len(oth))
    for tag, rs in (("ref", ref), ("alt", alt), ("other", oth)):
        out[f"{tag}_nm"] = nm_agg(rs)
        v = [r["end"] for r in rs]
        out[f"{tag}_end_dist_mean"] = round(st.mean(v), 1) if v else None
        out[f"{tag}_end_le5"] = sum(1 for d in v if d <= 5)
    # alt reads by NM bucket
    out["alt_by_nm"] = {}
    for r in alt:
        k = r["nm"]
        out["alt_by_nm"][k] = out["alt_by_nm"].get(k, 0) + 1
    # fragment-level check: do alt reads come in overlapping mate pairs (same fragment)?
    # approximate: count distinct (start, mate-ish) by start only and by name
    out["alt_distinct_names"] = len({r["name"] for r in alt})
    out["alt_distinct_starts"] = len({r["start"] for r in alt})
    out["ref_distinct_starts"] = len({r["start"] for r in ref})
    # neighbourhood mismatches: mismatch rate per column +/-10bp per read group
    lo, hi = POS0 - 10, POS0 + 11
    cols = bam.pileup(CHROM, lo, hi, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
    alt_names = {r["name"] for r in alt}
    mism = {False: {}, True: {}}
    for col in cols:
        p = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_sequence is None or a.is_duplicate or a.is_secondary or a.is_supplementary:
                continue
            b = a.query_sequence[q].upper()
            refb = a.get_reference_sequence()[q] if a.get_reference_sequence() else None
            try:
                refb = a.query_alignment_sequence  # fallback
            except Exception:
                pass
            # determine expected ref base via reference position using bam reference
            key = is_alt = a.query_name in alt_names
            if b != REF and p != POS0 and b not in mism[key]:
                mism[key][b] = mism[key].get(b, 0) + 1
            mism[key][b] = mism[key].get(b, 0) + 0
    out["neigh_mismatch_reads_altGroup"] = len(mism[True])
    return out


def main():
    bt = bam_access.open_tumor()
    t = profile(bt)
    bt.close()
    bn = bam_access.open_normal()
    n = profile(bn)
    bn.close()
    print("TUMOR :", json.dumps(t))
    print("NORMAL:", json.dumps(n))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0324/supplemental.json", "w") as fh:
        json.dump(dict(tumor=t, normal=n), fh, indent=2)


if __name__ == "__main__":
    main()