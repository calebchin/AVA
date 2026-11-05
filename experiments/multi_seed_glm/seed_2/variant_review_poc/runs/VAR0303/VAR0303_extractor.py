#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0303 adjudication.

Changes vs the shared script (additive only; base features unchanged):
  1. Background NM distribution of REF reads at the locus (is alt-NM elevated
     relative to the local background?).
  2. Context-base mismatch check: for each ±5bp flanking position in TUMOR and
     NORMAL, count primary reads whose base != GRCh38-independent reference as
     seen by the majority/pileup itself... simplified: count non-modal base per
     flanking column (local error-noise rate) so the C at the candidate column
     can be compared against neighboring column noise.
  3. Per-alt-read mate info: alt read TLEN sign / mate coordinate sanity
     (fragment-level coherence) is summarized as distinct starts already; kept.
  4. Alt read per-read full NM detail table retained; add per-alt-read
     mismatch positions via get_aligned_pairs? Not needed; NM suffices.
Only reads the two alignment files via bam_access; no labels/annotations.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access


def flanking_noise(bam, chrom, pos1, flank=5):
    """Per-flanking-column: primary depth and count of reads whose base differs
    from that column's modal base (local substitution-noise rate)."""
    pos0 = pos1 - 1
    out = []
    for p in range(pos0 - flank, pos0 + flank + 1):
        counts = {}
        n = 0
        for col in bam.pileup(chrom, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0,
                              ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qpos].upper()
                n += 1
                counts[b] = counts.get(b, 0) + 1
        modal_b, modal_c = (None, 0)
        for b, c in counts.items():
            if c > modal_c:
                modal_b, modal_c = b, c
        mism = n - modal_c if modal_b and n else 0
        out.append(dict(pos=p + 1, depth=n, modal=modal_b,
                        non_modal=mism,
                        non_modal_frac=round(mism / n, 4) if n else None))
    return out


def ref_nm_hist(bam, chrom, pos1, ref):
    pos0 = pos1 - 1
    nms = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() != ref.upper():
                continue
            try:
                nms.append(int(aln.get_tag("NM")))
            except KeyError:
                pass
    return nms


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    ap.add_argument("--base_evidence", default=None, help="unmodified extractor JSON to extend")
    a = ap.parse_args()

    with open(a.out) as fh:
        report = json.load(fh)

    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    for tag, bam in (("tumor", bt), ("normal", bn)):
        hist = ref_nm_hist(bam, a.chrom, a.pos, a.ref)
        n = len(hist)
        report[tag + "_ref_nm"] = dict(
            n=n, mean=round(sum(hist) / n, 3) if n else None,
            median=st.median(hist) if n else None,
            max=max(hist) if n else None,
            frac_nm_ge3=round(sum(1 for x in hist if x >= 3) / n, 4) if n else None)
        report[tag + "_flanking"] = flanking_noise(bam, a.chrom, a.pos)
    bt.close(); bn.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: report[k] for k in ("tumor_ref_nm", "normal_ref_nm")}, indent=2))
    for tag in ("tumor", "normal"):
        print(tag.upper(), json.dumps(report[tag + "_flanking"]))


if __name__ == "__main__":
    main()