#!/usr/bin/env python
"""VAR0189 custom additions on top of the shared extractor features.

Changes vs shared script:
  * also profiles REF reads at this site: NM distribution, end-dist distribution,
    BQ, MAPQ, strand split -- so alt-read NM/end-dist/BQ can be compared against
    the local background rather than judged in a vacuum.
  * prints a ref-read table (start, strand, nm, end_dist) to inspect whether ref
    reads share the same NM ~2-3 background.
Everything else is copied from the shared extractor semantics.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0189/custom_features.json"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def hist(vals):
    from collections import Counter
    return dict(sorted(Counter(vals).items()))


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                ins_forward = int(aln.get_tag("fz"))  # not guaranteed; ignore
            except KeyError:
                pass
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                             ref_start=int(aln.reference_start),
                             is_dup=bool(aln.is_duplicate), is_sec=bool(aln.is_secondary),
                             is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                             readlen=aln.query_length))
    prim = [r for r in rows if not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
            and r["base"] is not None]
    out = {"total": len(rows), "primary": len(prim),
           "bases": hist([r["base"] for r in prim]),
           "readlen": agg([r["readlen"] for r in prim])}
    for tag, filt in (("ref", lambda r: r["base"] == ref), ("alt", lambda r: r["base"] == alt)):
        sel = [r for r in prim if filt(r)]
        out[tag] = dict(
            n=len(sel), strand_fwd=sum(1 for r in sel if not r["is_rev"]),
            strand_rev=sum(1 for r in sel if r["is_rev"]),
            bq=agg([r["bq"] for r in sel]), mapq=agg([r["mapq"] for r in sel]),
            nm=agg([r["nm"] for r in sel]), nm_hist=hist([r["nm"] for r in sel]),
            end_dist=agg([r["end_dist"] for r in sel]),
            end_dist_hist=hist([r["end_dist"] for r in sel]),
            readlen=agg([r["readlen"] for r in sel]),
            distinct_starts=len({r["ref_start"] for r in sel}),
            table=[dict(start=r["ref_start"], strand=("-" if r["is_rev"] else "+"),
                        nm=r["nm"], end_dist=r["end_dist"], bq=r["bq"]) for r in sel])
    return out


def main():
    chrom, pos, ref, alt = "chr12", 10259769, "C", "T"
    bt = bam_access.open_tumor()
    tumor = profile(bt, chrom, pos, ref, alt); bt.close()
    bn = bam_access.open_normal()
    normal = profile(bn, chrom, pos, ref, alt); bn.close()
    report = dict(variant_id="VAR0189", locus=f"{chrom}:{pos}",
                  custom_notes="added ref-read background (NM, end_dist, BQ, MAPQ, strand, readlen) + base histogram + read lengths; per-read tables for ref and alt.",
                  tumor=tumor, normal=normal)
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)

    for name, s in (("TUMOR", tumor), ("NORMAL", normal)):
        print(f"== {name} == bases={s['bases']} readlen={s['readlen']}")
        for tag in ("ref", "alt"):
            g = s[tag]
            print(f" {tag} n={g['n']} fwd/rev={g['strand_fwd']}/{g['strand_rev']} "
                  f"bq={g['bq']['median']}/{g['bq']['min']} mapq={g['mapq']['median']}/{g['mapq']['min']} "
                  f"nm={g['nm']} end_dist={g['end_dist']} starts={g['distinct_starts']}")
            print(f"  nm_hist={g['nm_hist']}")
            print(f"  end_hist={g['end_dist_hist']}")


if __name__ == "__main__":
    main()