#!/usr/bin/env python
"""Supplementary views for VAR0252 chr5:67282064 C>T (read-level only).

1. NM (mismatch) distribution of REF vs ALT primary reads at the locus.
2. Local context: every non-ref base called in a +/-60bp window (pileup over the
   window), to spot neighboring mismatches in the alt reads (misalignment signal).
No caller/label data. Only alignment files via bam_access.
"""
import json, sys, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr5", 67282064 - 1
REF, ALT = "C", "T"


def view(bam, tag, win=60):
    rec = {"sample": tag, "window_1based": [POS0 - win + 1, POS0 + win + 1]}
    # pass 1: NM baseline at locus
    ref_nms, alt_nms = [], []
    alt_ids = set()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            qp = pr.query_position
            b = aln.query_sequence[qp].upper() if (qp is not None and aln.query_sequence) else None
            if b == ALT:
                alt_nms.append(nm); alt_ids.add(id(aln))
            elif b == REF:
                ref_nms.append(nm)
    rec["nm_ref_hist"] = {str(k): v for k, v in sorted(Counter(ref_nms).items(), key=lambda kv: (kv[0] is None, kv[0]))}
    rec["nm_ref_median"] = st.median(ref_nms) if ref_nms else None
    rec["nm_alt_hist"] = {str(k): v for k, v in sorted(Counter(alt_nms).items(), key=lambda kv: (kv[0] is None, kv[0]))}

    # pass 2: pileup across window; record every non-ref base and which reads
    wind = defaultdict(list)
    nonref_reads = set()
    for col in bam.pileup(CHROM, POS0 - win, POS0 + win + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            if b != REF and b != "*":
                bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
                wind[rp + 1].append({"base": b, "bq": bq, "is_alt_read": id(aln) in alt_ids})
                nonref_reads.add((rp + 1, b))
    rec["window_nonref_columns"] = {str(p): rows for p, rows in sorted(wind.items())}
    rec["n_nonref_columns_in_window"] = len(wind)
    return rec


def main():
    out = {}
    for opener, tag in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
        bam = opener()
        out[tag] = view(bam, tag)
        bam.close()
    path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0252/context_vars.json"
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()