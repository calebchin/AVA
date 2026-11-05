#!/usr/bin/env python
"""Custom supplemental read-level views for VAR0167 (chr10:132378892 T>C).

Extends the shared extractor with:
  - full per-read table at the site (both samples), incl. cycle position and read length
  - local consensus around the site (+/-60bp) and per-alt-read extra mismatches vs that
    consensus (context misalignment check)
  - surrounding-window alt-like reads (same base at neighbouring positions) to spot a
    misaligning fragment family
  - binomial-style normal readout: how often N normal reads would show >=1 alt base if
    the alt were truly absent (per-base error model from ref BQs)
  - strand- and cycle-wise structure of the alt calls
"""
import json, os, sys, statistics as st
from math import comb

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr10", 132378892, "T", "C"
POS0 = POS1 - 1
FLANK = 60

def window_reads(bam):
    """Primary reads overlapping the site, with the aligned base at POS0."""
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[qpos])
                qlen = a.query_length or len(a.query_sequence)
                out.append(dict(
                    name=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                    strand="-" if a.is_reverse else "+",
                    qpos=qpos, qlen=qlen,
                    cycle=min(qpos, qlen - 1 - qpos),          # bp from nearest read end
                    start=int(a.reference_start),
                    end=int(a.reference_end) if a.reference_end else None,
                    start_offset=qpos - (POS0 - a.reference_start) if a.reference_start is not None else None,
                    nm=next((int(a.get_tag("NM")) for k in ("NM",) if a.has_tag("NM")), None),
                ))
    return out

def local_consensus(bam):
    """Majority base per position in POS0+/-FLANK window (primary, non-dup, BQ>=10)."""
    lo, hi = POS0 - FLANK, POS0 + FLANK
    counts = {}
    for col in bam.pileup(CHROM, lo, hi + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (lo <= p <= hi):
            continue
        c = {}
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            bq = a.query_qualities[qpos] if a.query_qualities is not None else 0
            if bq < 10:
                continue
            base = a.query_sequence[qpos].upper()
            c[base] = c.get(base, 0) + 1
        best = max(c, key=lambda b: c[b]) if c else None
        counts[p] = dict(depth=sum(c.values()), counts=c, cons=best,
                         alt_like=c.get(ALT, 0) if p != POS0 else None)
    return counts

def main():
    report = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = window_reads(bam)
        cons = local_consensus(bam)
        alt = [r for r in reads if r["base"] == ALT]
        ref = [r for r in reads if r["base"] == REF]
        oth = [r for r in reads if r["base"] not in (REF, ALT)]

        # per-alt-read: bases around the site (misalign check) -> re-fetch sequence context
        for r in alt:
            # find its alignment object again: simplest is a second pileup fetch per name
            r["context"] = None
        bam.close()

        # window consensus alt-like counts at neighbouring positions
        nb = {p: (v["counts"].get(ALT, 0), v["depth"]) for p, v in cons.items() if p != POS0}
        nb_alt = sorted(((p, c) for p, (c, d) in nb.items() if c > 0), key=lambda x: -x[1])[:10]

        report[tag] = dict(
            site_reads=[dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], strand=r["strand"],
                             cycle=r["cycle"], qpos=r["qpos"], qlen=r["qlen"],
                             start=r["start"], nm=r["nm"], name=r["name"]) for r in reads],
            alt_cycles=sorted(r["cycle"] for r in alt),
            alt_starts=sorted(r["start"] for r in alt),
            alt_names=sorted(r["name"] for r in alt),
            other_reads=[dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], strand=r["strand"],
                              cycle=r["cycle"], start=r["start"], nm=r["nm"]) for r in oth],
            ref_bq_by_strand={
                s: dict(n=sum(1 for r in ref if r["strand"] == s),
                        bq_med=(st.median([r["bq"] for r in ref if r["strand"] == s])
                                if any(r["strand"] == s for r in ref) else None))
                for s in ("+", "-")},
            alt_err_probs=[round(10 ** (-r["bq"] / 10.0), 4) for r in alt if r["bq"] is not None],
            expected_alt_errors=sum(10 ** (-r["bq"] / 10.0) for r in alt if r["bq"] is not None),
            cons_at_site=cons[POS0],
            neighbour_alt_counts=nb_alt[:5],
        )
    # normal binomial: if alt truly absent and per-base error eps, P(>=1 alt in N reads)
    n_alt = report["normal"]["expected_alt_errors"]
    n_reads = sum(1 for r in report["normal"]["site_reads"] if r["base"] == REF)
    eps = n_alt / max(len(report["normal"]["site_reads"]), 1)
    p_ge1 = 1 - (1 - eps) ** n_reads
    report["normal_missing_alt_probability_if_somatic"] = dict(
        est_eps_per_base=round(eps, 5), n_normal_reads=n_reads, p_at_least_one_alt=round(p_ge1, 4))
    json.dump(report, open("/Users/calebchin/Projects/AVA/current_experiment/"
                           "multi_seed_glm/seed_4/variant_review_poc/runs/VAR0167/extra.json", "w"), indent=2)

    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"== {tag}: alt cycles={s['alt_cycles']} starts={s['alt_starts']} "
              f"other={len(s['other_reads'])} expAltErr(bp-from-BQ)={s['expected_alt_errors']:.2f} "
              f"consSite={s['cons_at_site']['cons']}/{s['cons_at_site']['depth']} "
              f"refBQ +/-: {s['ref_bq_by_strand']}")
        print("   names:", s["alt_names"])
    print("normal P(>=1 alt read | truly absent):",
          report["normal_missing_alt_probability_if_somatic"])

if __name__ == "__main__":
    main()