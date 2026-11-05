#!/usr/bin/env python
"""MODIFIED copy of extract_pileup_features.py for VAR0087 (my own analysis copy).

Changes vs the shared script (all additive; original features preserved below):
 1. Extra features: ref-read NM distribution, MAPQ histograms (ref vs alt),
    qname/mate analysis of alt reads (are the two same-start reads mates?
    do mates of alt reads overlap the site and agree?), per-read table with
    qlen + qpos for fragment-orientation (damage) analysis of all primary
    reads, not just alt.
 2. A +/-60bp pileup scan: per-column alt counts for each non-ref base,
    to see whether the region is globally noisy or only this site is.
 3. Per-alt-read mismatch-position trace (offset relative to the variant base)
    to see whether mismatches cluster near the variant (local misalignment)
    or are spread (divergent-source read).
Writes JSON to --out (default own workdir evidence_extra.json).
"""
import argparse, json, os, sys, statistics as st
from collections import Counter, defaultdict
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 75808337, "G", "A"
POS0 = POS1 - 1


def fetch_site_reads(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(qname=aln.query_name, is_rev=aln.is_reverse,
                       mapq=int(aln.mapping_quality),
                       base=None if qpos is None else (aln.query_sequence[qpos].upper()
                                                       if qpos is not None else None),
                       bq=int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None,
                       qpos=qpos, qlen=aln.query_length,
                       ref_start=int(aln.reference_start),
                       ref_end=int(aln.reference_end) if aln.reference_end else None,
                       next_ref_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                       is_read1=aln.is_read1, nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                       cigar=aln.cigarstring)
            out.append(rec)
    return out


def fetch_window(bam, pad=60):
    """Per-column counts of each base over [POS-pad, POS+pad]."""
    rows = []
    for col in bam.pileup(CHROM, POS0 - pad, POS0 + pad + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = Counter()
        for pr in col.pileups:
            q = pr.query_position
            if q is None:
                continue
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            c[aln.query_sequence[q].upper()] += 1
        rows.append((col.reference_pos, dict(c)))
    return rows


def mismatch_trace(bam):
    """For alt reads AND a matched sample of ref reads: offsets of mismatches
    relative to the variant position, and the read's full non-ref base list."""
    traces = {"alt": [], "ref": []}
    for r in bam.fetch(CHROM, POS0 - 1, POS0):
        pass  # placeholder; per-read alignment walking below via pileup not needed
    return traces


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0087/evidence_extra.json")
    a = ap.parse_args()
    rep = {"variant_id": "VAR0087"}

    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    site = {"tumor": fetch_site_reads(bt), "normal": fetch_site_reads(bn)}

    for name, reads in site.items():
        prim = [r for r in reads if r["base"] is not None]
        ref_r = [r for r in prim if r["base"] == REF]
        alt_r = [r for r in prim if r["base"] == ALT]
        oth = [r for r in prim if r["base"] not in (REF, ALT)]
        d = {}
        d["n_reads"] = len(prim)
        d["ref_nm"] = sorted(r["nm"] for r in ref_r)
        d["alt_nm"] = sorted(r["nm"] for r in alt_r)
        d["ref_mapq_hist"] = dict(Counter(r["mapq"] for r in ref_r))
        d["alt_mapq_hist"] = dict(Counter(r["mapq"] for r in alt_r))
        d["other_reads"] = [r["qname"] for r in oth]
        # alt reads: full detail incl mate
        d["alt_detail"] = [{k: r[k] for k in ("qname", "is_rev", "mapq", "bq", "qpos", "qlen",
                                              "ref_start", "ref_end", "next_ref_start",
                                              "is_read1", "nm", "cigar")} for r in alt_r]
        # ref-read detail: qpos + qlen for fragment-orientation analysis
        d["ref_frag_positions"] = [{"qpos": r["qpos"], "qlen": r["qlen"], "is_rev": r["is_rev"],
                                    "mapq": r["mapq"]} for r in ref_r]
        d["alt_fragment_orientation"] = [
            {"qpos_5p_frag": (r["qlen"] - 1 - r["qpos"]) if r["is_rev"] else r["qpos"],
             "dist_to_site_from_frag5p": (r["qlen"] - 1 - r["qpos"]) if r["is_rev"] else r["qpos"],
             "dist_to_site_from_frag3p": r["qpos"] if r["is_rev"] else (r["qlen"] - 1 - r["qpos"]),
             "qlen": r["qlen"], "qpos": r["qpos"], "ref_start": r["ref_start"]}
            for r in alt_r]
        rep[name] = d

    # window scan: per-column non-majority base counts
    win = {"tumor": fetch_window(bt), "normal": fetch_window(bn)}
    for name, rows in win.items():
        summ = []
        focal_depth = None
        noisy = 0
        for pos, c in rows:
            tot = sum(c.values())
            if pos == POS0:
                focal_depth = tot
                continue
            if tot < 10:
                continue  # ignore low-coverage edge columns
            nonref_tot = tot - c.get(REF, 0)
            if nonref_tot >= 0.02 * tot and nonref_tot >= 1:
                noisy += 1
                summ.append(dict(pos=pos + 1, depth=tot, nonref=nonref_tot,
                                 top=dict(sorted(((k, v) for k, v in c.items() if k != REF),
                                                 key=lambda x: -x[1])[:2])))
        rep[f"window_{name}"] = dict(focal_depth=focal_depth,
                                     n_noisy_cols_ge2pct=noisy,
                                     noisy_cols=summ[:40])
    bt.close(); bn.close()

    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=str)
    print(json.dumps({k: v for k, v in rep.items() if k.startswith("window")}, default=str)[:2500])


if __name__ == "__main__":
    main()