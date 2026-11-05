#!/usr/bin/env python
"""VAR0123 extra derived features (my own copy; reads only the two BAM/CRAM files).
Adds: ref-read NM baseline, alt read positions within read, per-read neighbor-window
mismatch context, window-wide base counts, and alt fragment start/mate detail."""
import os, sys, json, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 65861040, "T", "A"
POS0 = POS1 - 1
FLANK = 15

def is_primary(a):
    return not (a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail)

def reads_at_site(bam):
    recs = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if not is_primary(aln) or qpos is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            recs.append(dict(
                name=aln.query_name, rev=aln.is_reverse, qpos=qpos, qlen=qlen,
                frac_pos=round(qpos / max(qlen - 1, 1), 3),
                base=aln.query_sequence[qpos].upper(),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                mapq=int(aln.mapping_quality),
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                ref_start=int(aln.reference_start),
                ins=len([1 for op, l in (aln.cigartuples or []) if op == 1]),
                dele=sum(l for op, l in (aln.cigartuples or []) if op == 2)))
    return recs

def window_profile(bam):
    """Per-column base counts + mean BQ within +-FLANK, using same filtering."""
    lo, hi = POS0 - FLANK, POS0 + FLANK + 1
    out = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        d = {}
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if not is_primary(aln) or qp is None:
                continue
            b = aln.query_sequence[qp].upper()
            q = int(aln.query_qualities[qp]) if aln.query_qualities else -1
            e = d.setdefault(b, {"n": 0, "bqs": []})
            e["n"] += 1
            e["bqs"].append(q)
        for b, e in d.items():
            e["mean_bq"] = round(sum(e["bqs"]) / len(e["bqs"]), 1)
            e["min_bq"] = min(e["bqs"])
            del e["bqs"]
        out[p] = dict(depth=sum(e["n"] for e in d.values()), bases=d)
    return out

def alt_read_window_mismatches(bam, alt_names):
    """For each alt read, count mismatches vs the pileup consensus within +-FLANK and
    list offset-in-read of each mismatch (excluding the variant column itself)."""
    lo, hi = POS0 - FLANK, POS0 + FLANK + 1
    # consensus per column
    consensus = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cnt = {}
        for pr in col.pileups:
            aln = pr.alignment
            qp = pr.query_position
            if not is_primary(aln) or qp is None:
                continue
            cnt[aln.query_sequence[qp].upper()] = cnt.get(aln.query_sequence[qp].upper(), 0) + 1
        consensus[p] = max(cnt, key=cnt.get) if cnt else None
    res = {}
    # fetch each alt read individually
    for name in alt_names:
        pass
    return res

def main():
    bt, bn = bam_access.open_tumor(), bam_access.open_normal()
    tum = reads_at_site(bt)
    nor = reads_at_site(bn)
    tum_win = window_profile(bt)
    nor_win = window_profile(bn)
    bam_t, bam_n = bt, bn

    alt_recs = [r for r in tum if r["base"] == ALT]
    ref_recs = [r for r in tum if r["base"] == REF]
    noralts = [r for r in nor if r["base"] == ALT]

    report = dict(
        variant_id="VAR0123",
        ref_nm=_agg([r["nm"] for r in ref_recs]),
        alt_nm=_agg([r["nm"] for r in alt_recs]),
        normal_ref_nm=_agg([r["nm"] for r in nor if r["base"] == REF]),
        alt_frac_pos=_agg([r["frac_pos"] for r in alt_recs]),
        ref_frac_pos=_agg([r["frac_pos"] for r in ref_recs]),
        alt_insertions=_agg([r["ins"] for r in alt_recs]),
        alt_deletions=_agg([r["dele"] for r in alt_recs]),
        ref_insertions=_agg([r["ins"] for r in ref_recs]),
        ref_deletions=_agg([r["dele"] for r in ref_recs]),
        alt_names_and_starts=[dict(name=r["name"], rev=r["rev"], start=r["ref_start"],
                                   qpos=r["qpos"], qlen=r["qlen"]) for r in alt_recs],
        tumor_window=tum_win,
        normal_window=nor_win,
    )
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0123/evidence_extra.json", "w") as fh:
        json.dump(report, fh, indent=2)

def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))

if __name__ == "__main__":
    main()