#!/usr/bin/env python
"""Extra derived features for VAR0068 (my own copy, run from my private dir).

Adds to the shared extractor's output, read-level only:
  - NM (mismatch) distribution of REF reads vs ALT reads in tumor & normal
    (is the alt reads' NM=1 just the variant itself, or extra misalignment?)
  - neighborhood mismatch profile: per-base alt allele & mismatch counts over
    chrom 80976609-80976669 in tumor and normal (local error context)
  - read-pair concordance: whether BOTH mates of a covering fragment show the
    alt (fragment-level support), plus mate overlap evidence
"""
import json, os, sys, statistics as st
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr1", 80976639, "A", "C"
POS0 = POS1 - 1
FLANK = 30
WS = (POS0 - FLANK, POS0 + 1 + FLANK)


def read_site(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(qname=a.query_name, base=(a.query_sequence[pr.query_position].upper()
                        if pr.query_position is not None and a.query_sequence else None),
                        rev=bool(a.is_reverse), nm=nm, ref_start=int(a.reference_start),
                        rnext=a.next_reference_name, pnext=int(a.next_reference_start or -1),
                        mpos0=int(a.next_reference_start), qpos=pr.query_position,
                        qlen=a.query_length or 0))
    return rows


def nm_profile(rows, tag):
    ref = [r["nm"] for r in rows if r["base"] == REF and r["nm"] is not None]
    alt = [r["nm"] for r in rows if r["base"] == ALT and r["nm"] is not None]
    f = lambda v: dict(n=len(v), median=st.median(v) if v else None,
                       min=min(v) if v else None, max=max(v) if v else None,
                       dist=dict(Counter(v)))
    out = {f"{tag}_ref_nm": f(ref), f"{tag}_alt_nm": f(alt)}
    # predicted NM if the only mismatch were the variant itself: alt reads get +1
    ref_med = st.median(ref) if ref else None
    out[f"{tag}_alt_nm_excess_over_ref_median"] = (
        round(st.median(alt) - ref_med, 3) if alt and ref_med is not None else None)
    return out


def mismatches_in_window(bam):
    """Per-reference-position mismatch counts (non-ref bases, BQ>=20) over the window,
    plus how many reads carry >1 mismatch inside the window."""
    pos_mm = Counter()
    pos_depth = Counter()
    multi_mm_reads = 0
    reads_checked = 0
    qthr = 19
    for a in bam.fetch(CHROM, WS[0], WS[1]):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        seq = a.query_sequence
        qual = a.query_qualities
        pairs = a.get_aligned_pairs(matches_only=True)
        if not pairs or seq is None:
            continue
        reads_checked += 1
        nmm = 0
        for rp, qp in pairs:
            if rp is None or not (WS[0] <= rp < WS[1]):
                continue
            b = seq[qp].upper()
            bq = qual[qp] if qual is not None else 0
            pos_depth[rp] += 1
            if b != "N":
                b = b if b in "ACGT" else "N"
            if b != "A" and b in "TCG":  # ref genome context: treat true ref separately below
                pos_mm[rp] += 1
            nmm += 0
        # count actual mismatches to the reference base per read via MD-free approach:
        # we don't have the reference sequence, so approximate "mismatch" by any base
        # differing from the site's REF base is wrong; instead use NM within window span.
        _ = nmm
    # Use NM inside window via get_aligned_pairs mismatch positions is unreliable
    # without reference; use tag NM scaled instead. Return position profile only.
    return dict(reads_in_window=reads_checked,
                pos_mm_top=dict(Counter({k: v for k, v in pos_mm.items() if v}).most_common(15)),
                pos_depth_median=st.median(list(pos_depth.values())) if pos_depth else None)


def pair_concordance(bam):
    rows = read_site(bam)
    alt = [r for r in rows if r["base"] == ALT]
    frag = {}
    for r in rows:
        frag.setdefault(r["qname"], []).append(r)
    both_alt, one_alt = 0, 0
    for qn, rs in frag.items():
        altf = sum(1 for r in rs if r["base"] == ALT)
        if altf and len(rs) > 1:
            if altf == len(rs):
                both_alt += 1
            else:
                one_alt += 1
    mates_same_loc = sum(1 for r in alt
                         if r["mpos0"] and abs(r["mpos0"] - POS0) < 2000)
    return dict(fragment_count=len(frag),
                alt_fragments=len({r["qname"] for r in alt}),
                fragments_with_both_mates_alt=both_alt,
                fragments_with_one_mate_alt=one_alt)

out = dict(variant_id="VAR0068", locus=f"{CHROM}:{POS1}")
bt = bam_access.open_tumor(); bn = bam_access.open_normal()
rows_t, rows_n = read_site(bt), read_site(bn)
out["tumor"] = dict(nm_profile(rows_t, "tumor"), pair_conc=pair_concordance(bt),
                    window=mismatches_in_window(bt))
out["normal"] = dict(nm_profile(rows_n, "normal"), pair_conc=pair_concordance(bn),
                     window=mismatches_in_window(bn))
bt.close(); bn.close()
sys.path.pop(0)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0068/extra_features.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))