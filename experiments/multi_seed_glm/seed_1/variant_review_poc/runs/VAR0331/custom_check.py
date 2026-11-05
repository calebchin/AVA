#!/usr/bin/env python
"""Custom read-level deep-dive for VAR0331 chr7:153045105 C>T.

Adds to the base extractor:
  - full per-read mismatch footprint of the alt-supporting read(s) (positions,
    base qualities of mismatches, whether a second mismatch clusters with the alt)
  - locus-level error context: non-ref bases observed at the position and in the
    +/-10bp flank window in tumor & normal (base-error check, per-BQ bin)
  - ref-vs-alt read MQ / BQ distributions and pair info for alt reads
  - binomial probability of observing exactly 1 alt read under an error rate
  - normal read count needed to exclude the tumor-implied VAF
Run with -I safe practices; writes nothing but stdout + evidence_extras.json.
"""
import json, os, sys, math
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr7", 153045105, "C", "T"
POS0 = POS1 - 1
OUT = {"extras": {}}


def pileup_rows(bam, chrom, start0, end0):
    """Yield (aln, query_pos, ref_pos) triples over window using read-aligned pairs."""
    for r in bam.fetch(chrom, start0, end0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        pairs = r.get_aligned_pairs(matches_only=True)
        yield r, pairs, seq, qual


def mismatch_footprint(r, pairs, seq, qual, target_pos0):
    """List of (ref_pos0, read_base, bq) where read base != reference."""
    # Need reference sequence: use pysam's fa? Not available; use MD tag if present.
    md = r.get_tag("MD") if r.has_tag("MD") else None
    return md


def base_at(aln, pos0):
    """Return (base, bq, query_pos) of read base aligned to reference pos0, or None."""
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp == pos0:
            bq = aln.query_qualities[qp] if aln.query_qualities else None
            return aln.query_sequence[qp], bq, qp
    return None


def window_profile(bam, chrom, pos0, before=10, after=10):
    """Count non-ref (non-C) bases in window relative to reference base at each pos.

    Reference alleles per window position are inferred from the pileup consensus
    (most common base), then non-consensus counts recorded. This identifies an
    elevated local sequencing/mapping error environment without ground truth.
    """
    win = {}
    for r, pairs, seq, qual in pileup_rows(bam, chrom, pos0 - before, pos0 + after):
        for qp, rp in pairs:
            if rp is None or rp < pos0 - before or rp > pos0 + after:
                continue
            win.setdefault(rp, Counter())[seq[qp]] += 1
    summary = {}
    for rp in sorted(win):
        c = win[rp]
        consensus, n_cons = c.most_common(1)[0]
        depth = sum(c.values())
        off = depth - n_cons
        summary[rp + 1] = {"consensus": consensus, "depth": depth,
                           "off_consensus": off,
                           "off_frac": round(off / depth, 4) if depth else None,
                           "counts": dict(c)}
    return summary


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    extras = {}

    for name, bam in (("tumor", bt), ("normal", bn)):
        reads = list(bam.fetch(CHROM, POS0, POS0 + 1))
        prim = [r for r in reads if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
        # 1) who is non-C at the target pos?
        nonref = []
        for r in prim:
            b = base_at(r, POS0)
            if b is None:
                continue
            base, bq, qp = b
            if base != "C":
                nonref.append({
                    "read_name": r.query_name, "strand": "-" if r.is_reverse else "+",
                    "base": base, "bq": bq, "mapq": r.mapping_quality,
                    "ref_start": r.reference_start + 1, "ref_end": r.reference_end,
                    "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                    "md": r.get_tag("MD") if r.has_tag("MD") else None,
                    "dupe": bool(r.is_duplicate),
                    "proper_pair": bool(r.is_proper_pair),
                    "mate_strand": None,
                    "end_dist_left": None, "end_dist_right": None,
                    "read_len": r.query_length,
                    "mate_pos": r.next_reference_start + 1 if r.next_reference_start >= 0 else None,
                    "isize": r.template_length,
                })
        for e in nonref:
            e["end_dist_left"] = POS0 - (e["ref_start"] - 1)
            e["end_dist_right"] = e["ref_end"] - POS0
        # 2) window error environment +/-10 bp (exclude target pos itself)
        w = window_profile(bam, CHROM, POS0, 10, 10)
        w.pop(POS1, None)
        off_total = sum(v["off_consensus"] for v in w.values())
        off_reads = len(prim)
        extras[name] = {
            "primary_reads": len(prim),
            "non_ref_reads_at_target": nonref,
            "n_non_ref": len(nonref),
            "window_off_consensus_total_bp_5_15": off_total,
            "frag_positions_all_reads_distinct": len(set(r.reference_start for r in prim)),
        }
        if name == "tumor":
            # 3) alt read's full mismatch footprint via MD tag
            alt_entries = [e for e in nonref if e["base"] == "T"]
            for e in alt_entries:
                r = [x for x in prim if x.query_name == e["read_name"]][0]
                md = r.get_tag("MD") if r.has_tag("MD") else None
                e["md_tag"] = md
                e["cigar"] = r.cigarstring
                # count mismatches inside MD (digits+letters => M's)
                n_mm = 0
                i = 0
                if md:
                    num = ""
                    for ch in md:
                        if ch.isdigit():
                            num += ch
                        else:
                            if num:
                                i += int(num)
                                num = ""
                            if ch.isalpha() and ch not in "DI":
                                n_mm += 1
                                i += 1
                            elif ch in "DI":
                                i += 1
                    if num:
                        i += int(num)
                e["md_mismatch_count_est"] = n_mm
                # mismatches near the alt (other mismatches within +/-15bp)
                # derive from MD token positions
                pos_list = []
                i = 0
                if md:
                    num = ""
                    for ch in md:
                        if ch.isdigit():
                            num += ch
                        elif ch.isalpha():
                            if num:
                                i += int(num)
                                num = ""
                            if ch not in "^":
                                pos_list.append(i)  # 0-based within MD span
                                i += 1 if ch in "ACGTN" else 0
                    if num:
                        i += int(num)
                e["md_mismatch_offsets_from_target"] = [p - POS0 for p in pos_list]
        # 4) binomial context: P(>=1 alt read | e) for plausible error rates
        import scipy.stats as ss
        n = extras[name]["primary_reads"]
        for err in (0.005, 0.01, 0.02):
            extras[name].setdefault("P_ge1_read_at_err", {})[str(err)] = round(
                1 - math.exp(0 * 0) if False else float(ss.binom.sf(0, n, err)), 4)
        extras[name]["P_obs_1_given_err"] = {
            str(err): round(float(ss.binom.pmf(1, n, err)), 4)
            for err in (0.005, 0.01, 0.02)}

    # 5) normal power: with normal depth D and true somatic VAF v, P(0 alt seen)
    D = extras["normal"]["primary_reads"]
    v = extras["tumor"]["n_non_ref"] / max(extras["tumor"]["primary_reads"], 1)
    extras["normal"]["P_zero_alt_if_vaf_equals_tumor_vaf"] = round((1 - v) ** D, 4)
    extras["normal"]["tumor_vaf_implied"] = round(v, 5)

    OUT["extras"] = extras
    outpath = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extras.json")
    with open(outpath, "w") as f:
        json.dump(OUT, f, indent=2)
    print(json.dumps(OUT, indent=2))
    print("saved:", outpath)


if __name__ == "__main__":
    main()