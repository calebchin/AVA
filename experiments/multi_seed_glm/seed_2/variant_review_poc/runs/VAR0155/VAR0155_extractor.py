#!/usr/bin/env python
"""VAR0155 custom extractor copy (modified from the shared script).

Changelog vs scripts/extract_pileup_features.py:
  * adds a ref-read baseline for NM and end-distance (so alt NM / end-clustering
    can be judged against the local background, not absolutes)
  * records read length and read cycle of each alt read
  * computes a +/-10bp mismatch context: per-position alternate-base counts among
    all primary reads, to see whether near-end C>A-looking errors are widespread
  * dumps the full alt-read rows (incl. mate start where available)
Writes only to this run directory.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 30647180, "C", "A"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0155/evidence.json"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def scan(bam):
    pos0 = POS1 - 1
    site_rows = []           # per-read info at the variant site
    ctx_alt = {}             # per-position counts of non-consensus bases in a +/-10 window
    ctx_depth = {}
    alt_full = []
    # single-pass pileup over the window
    for col in bam.pileup(CHROM, pos0 - 10, pos0 + 11, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        depth = 0
        bases = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            b = aln.query_sequence[qpos].upper()
            bases.append(b)
            depth += 1
            if p == pos0:
                qlen = aln.query_length or len(aln.query_sequence)
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                try:
                    mate_start = int(aln.next_reference_start)
                except Exception:
                    mate_start = None
                site_rows.append(dict(base=b, bq=bq, mapq=int(aln.mapping_quality),
                                      rev=bool(aln.is_reverse), qpos=qpos, qlen=qlen,
                                      end_dist=min(qpos, qlen - 1 - qpos), nm=nm,
                                      ref_start=int(aln.reference_start), mate_start=mate_start,
                                      proper=bool(aln.is_proper_pair)))
        if bases:
            # consensus base = most common; count deviations
            from collections import Counter
            c = Counter(bases)
            cons, ncons = c.most_common(1)[0]
            ctx_depth[p] = depth
            ctx_alt[p] = {b: n for b, n in c.items() if b != cons and p != pos0}
    ref_rows = [r for r in site_rows if r["base"] == REF]
    alt_rows = [r for r in site_rows if r["base"] == ALT]
    # how many deviations per position nearby (error-rate landscape)
    dev_profile = {p - POS1: (len(ctx_alt.get(p, {})), ctx_depth.get(p))
                   for p in sorted(ctx_depth) if p != pos0}
    return dict(
        site=dict(
            read_rows=site_rows,
            ref_nm_agg=agg([r["nm"] for r in ref_rows]),
            ref_enddist_agg=agg([r["end_dist"] for r in ref_rows]),
            ref_bq_agg=agg([r["bq"] for r in ref_rows]),
            ref_pos_agg=agg([r["ref_start"] for r in ref_rows]),
            ref_qlen_agg=agg([r["qlen"] for r in ref_rows]),
            alt_rows=alt_rows,
            alt_enddist_agg=agg([r["end_dist"] for r in alt_rows]),
            alt_bq_agg=agg([r["bq"] for r in alt_rows]),
            alt_starts=sorted(r["ref_start"] for r in alt_rows),
            alt_mate_starts=sorted(set(r["mate_start"] for r in alt_rows if r["mate_start"] is not None)),
            alt_cycle_agg=agg([r["qpos"] for r in alt_rows]),
            ref_strand=dict(f=sum(1 for r in ref_rows if not r["rev"]),
                            r=sum(1 for r in ref_rows if r["rev"])),
        ),
        neighborhood_deviations=dev_profile,
        pos0=pos0,
    )


def main():
    bt = bam_access.open_tumor()
    tn = scan(bt); bt.close()
    bn = bam_access.open_normal()
    nn = scan(bn); bn.close()
    out = json.load(open(OUT))  # keep the original extractor record
    out["custom_context"] = dict(tumor=tn, normal=nn,
                                 note=("modified-copy features: ref-read NM/end-dist/BQ baselines, "
                                       "read lengths, alt cycles & mate starts, +/-10bp deviation profile"))
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    for tag, s in (("TUMOR", tn["site"]), ("NORMAL", nn["site"])):
        print(f"[{tag}] site ref n={s['ref_nm_agg'].get('n')}")
        print(f"  ref NM: {s['ref_nm_agg']}")
        print(f"  ref end_dist: {s['ref_enddist_agg']}")
        print(f"  ref BQ: {s['ref_bq_agg']}")
        print(f"  ref qlen: {s['ref_qlen_agg']}")
        for r in s["alt_rows"]:
            print(f"  ALT base={r['base']} bq={r['bq']} mapq={r['mapq']} rev={r['rev']} "
                  f"qpos={r['qpos']}/{r['qlen']} end_dist={r['end_dist']} nm={r['nm']} "
                  f"start={r['ref_start']} mate={r['mate_start']}")
        print(f"  alt cycles: {s['alt_cycle_agg']}")
        print(f"  alt starts: {s['alt_starts']}  mate starts: {s['alt_mate_starts']}")
    print("neighborhood (offset: n_dev/noncons-base-types, depth):")
    print("  TUMOR ", tn["neighborhood_deviations"])
    print("  NORMAL", nn["neighborhood_deviations"])


if __name__ == "__main__":
    main()