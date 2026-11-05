#!/usr/bin/env python
"""Supplemental features for VAR0223 (my modified-extractor additions).

Based on a copy of scripts/extract_pileup_features.py; adds:
  * NM distribution of REF reads (so alt-read NM has a baseline)
  * local mismatch/indel burden within +/-50bp of the candidate, per read, from the
    MD tag (mismatch positions and deletions in reference coordinates)
  * alt-read fragment grouping
  * normal 0-alt 95% upper bound (Clopper-Pearson)
Writes VAR0223_extra.json and merges into evidence.json under "supplemental".
"""
import json, os, re, sys, statistics as st

WORK = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
sys.path.insert(0, WORK)
import bam_access

CHROM, POS1, REF, ALT = "chr6", 119669708, "C", "T"
POS0 = POS1 - 1
WIN = 50


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def parse_md(md):
    """Return (mismatch_ref_positions, deletion_ref_spans) from an MD tag string."""
    mism, dels = [], []
    ref = 0
    for tok in re.findall(r"\d+|\^?[A-Z]+", md):
        if tok[0] == "^":
            dels.append((ref, ref + len(tok) - 1))
            ref += len(tok) - 1
        elif tok[0].isdigit():
            ref += int(tok)
        else:  # one or more mismatched reference bases
            mism.extend(range(ref, ref + len(tok)))
            ref += len(tok)
    return mism, dels


def md_events(aln, win_lo, win_hi, skip):
    """(#mismatches in window excluding skip, #deleted bp in window excluding skip) via MD."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    if not isinstance(md, str):
        return None
    mism, dels = parse_md(md)
    m = sum(1 for p in mism if win_lo <= p < win_hi and p != skip)
    d = sum(1 for lo, hi in dels if min(hi, win_hi) - max(lo, win_lo) > 0
            and not (lo <= skip < hi))
    return m, d


def main():
    report = {"variant_id": "VAR0223", "window_bp": WIN, "modifications_note":
              "supplemental copy of extract_pileup_features.py: ref-read NM baseline, "
              "MD-tag local mismatch/indel burden within +/-50bp, fragment grouping, "
              "normal 0-alt Clopper-Pearson upper bound"}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        primary = []
        for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                            max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if c.reference_pos != POS0:
                continue
            for pr in c.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                nm = None
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    pass
                primary.append(dict(base=aln.query_sequence[pr.query_position].upper(),
                                    ref_start=int(aln.reference_start), is_rev=aln.is_reverse, nm=nm))
        ref_r = [r for r in primary if r["base"] == REF]
        alt_r = [r for r in primary if r["base"] == ALT]

        win_lo, win_hi = POS0 - WIN, POS0 + WIN + 1
        ref_m, ref_d, alt_m, alt_d, n_md = [], [], [], [], []
        for aln in bam.fetch(CHROM, win_lo, win_hi):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.query_sequence is None:
                continue
            if not (aln.reference_start <= POS0 < (aln.reference_end or 0)):
                continue
            # base carried at the candidate position, via aligned pairs
            base_at_pos = None
            for rp, qp in aln.get_aligned_pairs():
                if rp == POS0 and qp is not None:
                    base_at_pos = aln.query_sequence[qp].upper()
                    break
                if rp is not None and rp > POS0:
                    break  # deletion covering POS0
            if base_at_pos is None:
                continue
            ev = md_events(aln, win_lo, win_hi, POS0)
            if ev is None:
                continue
            m, d = ev
            n_md.append(m)
            if base_at_pos == REF:
                ref_m.append(m); ref_d.append(d)
            elif base_at_pos == ALT:
                alt_m.append(m); alt_d.append(d)

        report[name] = dict(
            alt_n=len(alt_r), ref_n=len(ref_r),
            ref_nm=agg([r["nm"] for r in ref_r]),
            alt_nm=agg([r["nm"] for r in alt_r]),
            nm_ge2_frac_alt=round(sum(1 for r in alt_r if r["nm"] and r["nm"] >= 2) / len(alt_r), 3) if alt_r else None,
            nm_ge2_frac_ref=round(sum(1 for r in ref_r if r["nm"] and r["nm"] >= 2) / len(ref_r), 3) if ref_r else None,
            local_mism_window50_ref=agg(ref_m), local_mism_window50_alt=agg(alt_m),
            local_indels_window50_ref=agg(ref_d), local_indels_window50_alt=agg(alt_d),
            alt_fragment_starts=sorted({r["ref_start"] for r in alt_r}),
        )
        bam.close()
    nd = report["normal"]["ref_n"] + report["normal"]["alt_n"]
    if nd:
        report["normal_alt_95pct_upper_vaf"] = round(1.0 - (0.05) ** (1.0 / nd), 4)
    with open(os.path.join(WORK, "VAR0223_extra.json"), "w") as fh:
        json.dump(report, fh, indent=2)

    ev_path = os.path.join(WORK, "evidence.json")
    with open(ev_path) as fh:
        ev = json.load(fh)
    ev["supplemental"] = report
    with open(ev_path, "w") as fh:
        json.dump(ev, fh, indent=2)

    for s in ("tumor", "normal"):
        d = report[s]
        print(f"{s.upper()}: ref_NM med={d['ref_nm']['median']} mean={d['ref_nm']['mean']} max={d['ref_nm']['max']} "
              f"nm>=2: alt={d['nm_ge2_frac_alt']} ref={d['nm_ge2_frac_ref']} "
              f"| +/-50bp mism mean ref={d['local_mism_window50_ref']['mean']} alt={d['local_mism_window50_alt']['mean']} "
              f"(med ref={d['local_mism_window50_ref']['median']} alt={d['local_mism_window50_alt']['median']}, "
              f"max ref={d['local_mism_window50_ref']['max']} alt={d['local_mism_window50_alt']['max']}, n={d['local_mism_window50_ref']['n'] + d['local_mism_window50_alt']['n']}) "
              f"| indels mean ref={d['local_indels_window50_ref']['mean']} alt={d['local_indels_window50_alt']['mean']}")
        print(f"  alt fragment starts ({len(d['alt_fragment_starts'])}): {d['alt_fragment_starts']}")
    if "normal_alt_95pct_upper_vaf" in report:
        print("normal 0-alt 95% upper VAF bound:", report["normal_alt_95pct_upper_vaf"])


if __name__ == "__main__":
    main()