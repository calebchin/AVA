"""Custom add-on features for VAR0116 chr11:35652302 G>A.

Derived features (computed with bam_access handles, same workspace scripts dir):
  A) Local mismatch context: for a +/-WIN window around the locus, count, per
     primary read carrying the ALT at the locus, additional query bases that
     disagree with the reference at other window positions with BQ>=20
     ("extra non-ref bases"). Artifact signature = alt reads carrying a cluster
     of other nearby mismatches (misaligned read segment), vs. alt reads that
     are otherwise clean.
  B) Reference-base agreement at the same window positions for REF reads, as
     background mismatch rate.
  C) Mate-overlap corroboration: among the ALT reads, how many have their mate
     also overlapping the locus; and any discordant mate flags (mate unmapped /
     mate on other chrom).
"""
import json
import bisect
import pysam            # noqa: F401  (used implicitly by handles)
from collections import Counter

import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr11", 35652302, "G", "A"
POS0 = POS1 - 1
WIN = 50
BQ_MIN = 20


def primary(aln):
    return not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail)


def ref_seq_window(bam):
    # use the pileup consensus of all primary reads as proxy reference if no ref file
    return None


def collect(bam):
    """Return list of per-read dicts with window mismatch info."""
    # fetch reads overlapping the window
    out = []
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if not primary(aln):
            continue
        if aln.query_sequence is None:
            continue
        seq = aln.query_sequence.upper()
        qual = aln.query_qualities
        # map reference positions -> query positions
        pos_to_q = {}
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp is not None:
                pos_to_q[rp] = qp
        at_locus_q = pos_to_q.get(POS0)
        base_at_locus = seq[at_locus_q] if at_locus_q is not None else None
        extra_mism = []
        for rp, qp in pos_to_q.items():
            if rp == POS0:
                continue
            if abs(rp - POS0) > WIN:
                continue
            b = seq[qp]
            if b is None:
                continue
            if b == REF:  # placeholder reference; refine below
                continue
            extra_mism.append(rp)
        out.append(dict(
            base_at_locus=base_at_locus,
            at_locus_q=at_locus_q,
            is_rev=aln.is_reverse,
            mapq=aln.mapping_quality,
            ref_start=aln.reference_start,
            mate_unmapped=aln.mate_is_unmapped,
            mate_same_chrom=(aln.next_reference_id == aln.reference_id) if aln.next_reference_id >= 0 else False,
            mate_start=aln.next_reference_start,
            extra_mism=extra_mism,
            query_name=aln.query_name,
        ))
    return out


def consensus_ref(bam_reads):
    """Build approximate reference bases at each window position from reads that
    agree in bulk: take the modal base per position (BQ-weighted count)."""
    counts = {}
    for aln in bam_reads:
        pass
    return None


def main():
    tb = bam_access.open_tumor()
    nb = bam_access.open_normal()
    res = {}

    for name, bam in (("tumor", tb), ("normal", nb)):
        # pass 1: collect reads overlapping locus (use pileup for locus carries)
        locus_reads = collect(bam)
        # modal base per window position = consensus reference proxy
        freq = {}

        def scan_window(bamobj):
            freq = {}
            for aln in bamobj.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
                if not primary(aln) or aln.query_sequence is None:
                    continue
                qual = aln.query_qualities
                for qp, rp in aln.get_aligned_pairs(matches_only=True):
                    if rp is None or not (POS0 - WIN <= rp <= POS0 + WIN):
                        continue
                    b = aln.query_sequence[qp].upper()
                    bq = int(qual[qp]) if qual is not None else 0
                    if bq < BQ_MIN:
                        continue
                    c = freq.setdefault(rp, Counter())
                    c[b] += 1
            return freq

        freq = scan_window(bam)
        consensus = {rp: max(c.items(), key=lambda kv: kv[1])[0] for rp, c in freq.items()}
        ref_at_locus = consensus.get(POS0)
        # per-read extra mismatches vs consensus
        def extra_vs_consensus(bamobj):
            extra_alt, extra_ref = [], []
            alt_n = ref_n = 0
            alt_reads_list = []
            for aln in bamobj.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
                if not primary(aln) or aln.query_sequence is None:
                    continue
                qual = aln.query_qualities
                pos_to_q = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True)}
                q = pos_to_q.get(POS0)
                if q is None:
                    continue
                base = aln.query_sequence[q].upper()
                extra = 0
                for rp, qp in pos_to_q.items():
                    if rp == POS0 or abs(rp - POS0) > WIN:
                        continue
                    cb = consensus.get(rp)
                    if cb is None:
                        continue
                    bq = int(qual[qp]) if qual is not None else 0
                    if bq < BQ_MIN:
                        continue
                    if aln.query_sequence[qp].upper() != cb:
                        extra += 1
                info = dict(base=base, extra=extra, mapq=aln.mapping_quality,
                            ref_start=aln.reference_start, mate_unmapped=aln.mate_is_unmapped,
                            mate_ref_start=aln.next_reference_start,
                            mate_same_chrom=(aln.next_reference_id == aln.reference_id))
                if base == ALT:
                    alt_n += 1
                    extra_alt.append(extra)
                    alt_reads_list.append(info)
                elif base == REF:
                    ref_n += 1
                    extra_ref.append(extra)
            return alt_n, ref_n, extra_alt, extra_ref, alt_reads_list

        alt_n, ref_n, extra_alt, extra_ref, alt_list = extra_vs_consensus(bam)
        # mate overlap corroboration for alt reads
        mate_overlaps = 0
        for a in alt_list:
            if a["mate_unmapped"]:
                continue
            if a["mate_same_chrom"] and abs(a["mate_ref_start"] - POS0) < 300:
                mate_overlaps += 1
        agg = lambda v: dict(n=len(v), mean=round(sum(v) / len(v), 3) if v else None,
                             med=sorted(v)[len(v) // 2] if v else None,
                             max=max(v) if v else None,
                             frac_zero=round(sum(1 for x in v if x == 0) / len(v), 3) if v else None)
        res[name] = dict(
            consensus_ref_at_locus=ref_at_locus,
            alt_n=alt_n, ref_n=ref_n,
            alt_extra_mismatches_window50=agg(extra_alt),
            ref_extra_mismatches_window50=agg(extra_ref),
            alt_with_zero_extra=round(sum(1 for x in extra_alt if x == 0) / alt_n, 3) if alt_n else None,
            ref_with_zero_extra=round(sum(1 for x in extra_ref if x == 0) / ref_n, 3) if ref_n else None,
            alt_reads_with_mate_overlapping_locus=mate_overlaps,
            alt_per_read=[dict(base=a["base"], mapq=a["mapq"], ref_start=a["ref_start"],
                               extra=a["extra"], mate_unmapped=a["mate_unmapped"],
                               mate_ref_start=a["mate_ref_start"]) for a in alt_list[:50]],
        )
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0116/evidence.json") as f:
        ev = json.load(f)
    ev["custom_context_features"] = res
    ev["custom_note"] = ("Derived by VAR0116_context.py (copy-run of helper bam_access): "
                         "+/-50bp window consensus-reference proxy; extra non-consensus bases "
                         "per alt/ref read with BQ>=20; mate-overlap corroboration for alt reads.")
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0116/evidence.json", "w") as f:
        json.dump(ev, f, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()