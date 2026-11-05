#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0074 (chr1:13378066 C>T).

Changes vs the shared script (extra features only, same data source):
  * mate-level check: for each alt/ref read, fetch its mate; if the mate overlaps
    the locus, record the mate's base at the locus (overlapping-pair concordance).
  * read1/read2 flag distribution among alt reads (strand + mate-tag pattern).
  * other mismatches carried by alt reads within +/-10 bp of the locus, and whether
    any *shared* alternate mismatch position exists across >=2 alt reads
    (local misalignment / clustered-error signature).
  * ref-read NM baseline and ref-read "alt-like" per-base extras at the locus.
  * the actual base identity of any 'other' reads.
  * normal sample: also report ALL non-ref bases regardless of quality (already
    min_bq=0) plus per-base counts, to see any trace of the alt allele.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter
import pysam
from scipy.stats import fisher_exact, binomtest
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

FLANK = 10


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def collect(bam, chrom, pos1, ref):
    pos0 = pos1 - 1
    ref = ref.upper()
    col_rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            col_rows.append(dict(
                base=base, bq=bq, qpos=qpos, mapq=int(aln.mapping_quality),
                is_rev=bool(aln.is_reverse), read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                nm=nm, is_dup=bool(aln.is_duplicate), is_sec=bool(aln.is_secondary),
                is_supp=bool(aln.is_supplementary), qcfail=bool(aln.is_qcfail),
                qname=aln.query_name, ref_start=int(aln.reference_start),
                ref_end=int(aln.reference_end) if aln.reference_end is not None else None,
                del_or_skip=(qpos is None), aln=aln))
    return col_rows


def mate_base(bam, chrom, pos1, aln):
    """Return (overlaps, base, bq, is_rev) of the read's mate at this locus."""
    try:
        mate = bam.mate(aln)
    except (ValueError, OSError):
        return (False, None, None, None)
    if mate.reference_start is None or mate.reference_end is None:
        return (False, None, None, None)
    if not (mate.reference_start <= pos1 - 1 < mate.reference_end):
        return (False, None, None, None)
    for qpos, refp in mate.get_aligned_pairs(matches_only=True):
        if refp == pos1 - 1 and mate.query_sequence is not None:
            bq = mate.query_qualities[qpos] if mate.query_qualities is not None else None
            return (True, mate.query_sequence[qpos].upper(), bq, bool(mate.is_reverse))
    return (True, None, None, None)


def flank_mismatches(bam, aln, chrom, pos1, flank=FLANK):
    """Per-aligned-base non-reference observations within flank bp of the locus."""
    hits = []
    if aln.query_sequence is None:
        return hits
    ref_cmp = pysam.FastaFile  # no reference fasta available; use consensus-of-others instead
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    ref = a.ref.upper(); alt = a.alt.upper(); pos0 = a.pos - 1

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", extra_window_bp=FLANK)

    for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows = collect(bam, a.chrom, a.pos, ref)

        def is_ok(r):
            return not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["qcfail"] or r["del_or_skip"])

        prim = [r for r in rows if is_ok(r)]
        ref_r = [r for r in prim if r["base"] == ref]
        alt_r = [r for r in prim if r['base'] == alt]
        oth_r = [r for r in prim if r["base"] not in (ref, alt)]

        out = dict(
            primary_depth=len(prim), ref_count=len(ref_r), alt_count=len(alt_r),
            other_base_counts=dict(Counter(r["base"] for r in oth_r)),
            vaf=round(len(alt_r) / max(1, len(ref_r) + len(alt_r)), 4),
            alt_fwd=sum(1 for r in alt_r if not r["is_rev"]),
            alt_rev=sum(1 for r in alt_r if r["is_rev"]),
            alt_read1=sum(1 for r in alt_r if r["read1"]),
            alt_read2=sum(1 for r in alt_r if r["read2"]),
            alt_mapq=_agg([r["mapq"] for r in alt_r]),
            ref_mapq=_agg([r["mapq"] for r in ref_r]),
            alt_bq=_agg([r["bq"] for r in alt_r]),
            ref_bq=_agg([r["bq"] for r in ref_r]),
            alt_nm=_agg([r["nm"] for r in alt_r]),
            ref_nm=_agg([r["nm"] for r in ref_r]),
            alt_distinct_starts=len({r["ref_start"] for r in alt_r}),
        )

        # Mate concordance for every alt read at the locus
        mate_info = []
        mate_both_alt = mate_one_alt = mate_ref = mate_unavail = 0
        fragment_keys = set()
        for r in alt_r:
            overlaps, mbase, mbq, mrev = mate_base(bam, a.chrom, a.pos, r["aln"])
            frag = (r["qname"], r["read1"])
            fragment_keys.add(r["qname"])
            if overlaps and mbase is not None:
                if mbase == alt:
                    mate_both_alt += 1
                else:
                    mate_one_alt += 1
                mate_info.append(dict(qname=r["qname"], strand=("-" if r["is_rev"] else "+"),
                                      mate_base=mbase, mate_bq=mbq, mate_rev=mrev))
            else:
                mate_unavail += 1
        out["alt_mate_pairs_overlapping_both_alt"] = mate_both_alt
        out["alt_mate_pairs_overlapping_mate_disagrees"] = mate_one_alt
        out["alt_mate_no_overlap_or_unavailable"] = mate_unavail
        out["alt_distinct_query_names"] = len(fragment_keys)
        out["alt_mate_table"] = mate_info[:40]

        # shared extra mismatches: for each alt read, list every aligned base that
        # differs from the majority base at that column across the +/-FLANK window.
        # Build a lightweight per-column consensus from ALL primary reads.
        col_min = max(0, pos0 - FLANK)
        col_max = pos0 + FLANK
        cols = {p: Counter() for p in range(col_min, col_max)}
        for col in bam.pileup(a.chrom, col_min, col_max, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos in cols:
                for pr in col.pileups:
                    aln = pr.alignment
                    if pr.query_position is not None and aln.query_sequence is not None and not (
                            aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail):
                        cols[col.reference_pos][aln.query_sequence[pr.query_position].upper()] += 1
        extra_mm = Counter()
        shared_extra = Counter()
        for r in alt_r:
            aln = r["aln"]
            for qpos, refp in aln.get_aligned_pairs(matches_only=True):
                if col_min <= refp <= col_max and refp != pos0:
                    b = aln.query_sequence[qpos].upper()
                    ccol = cols.get(refp)
                    if not ccol:
                        continue
                    cons = ccol.most_common(1)[0][0]
                    if b != cons and b != ref:
                        extra_mm[(refp, cons, b)] += 1
        # an "extra mismatch" shared by >=2 alt reads at the same column with same direction
        shared_extra = {f"{p}:{c}>{b}": n for (p, c, b), n in extra_mm.items() if n >= 2}
        out["alt_extra_mismatch_positions_ge2reads"] = shared_extra
        out["alt_extra_mismatch_total_events"] = sum(extra_mm.values())

        # ref reads: any ref read showing the ALT base elsewhere? (no) -- instead give
        # alt-like observations among ref reads in window (fraction of columns noisy)
        out["window_alt_base_counts_per_col"] = {str(p): c.get(alt, 0) for p, c in cols.items()}

        report[sample] = out
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()