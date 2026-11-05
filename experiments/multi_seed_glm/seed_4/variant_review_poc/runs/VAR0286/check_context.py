#!/usr/bin/env python
"""Neighborhood scan + fragment identity check for VAR0286 (extends custom extractor).
  - per-position pileup counts (ref base / alt-like bases) across 85701861..85701921 in tumor & normal
  - qnames of the 3 tumor alt reads (mate/fragment relationship)
  - reference-region base composition via consensus (C/T-richness check)
"""
import json, os, sys
import pysam
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr12"
POS1 = 85701891
LO0, HI1 = POS1 - 1 - 30, POS1 - 1 + 31  # 0-based window


def pileup_counts(bam, pos0):
    c = Counter()
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            c[aln.query_sequence[pr.query_position].upper()] += 1
    return dict(c)


def main():
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        pos_counts = {}
        for p in range(LO0, HI1):
            cnts = pileup_counts(bam, p)
            if cnts:
                pos_counts[p + 1] = cnts
        # qnames of alt reads at the site
        alt_qnames = []
        for col in bam.pileup(CHROM, POS1 - 1, POS1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS1 - 1:
                continue
            for pr in col.pileups:
                aln, qp = pr.alignment, pr.query_position
                if aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.is_duplicate:
                    continue
                if qp is None or aln.query_sequence is None:
                    continue
                if aln.query_sequence[qp].upper() == "T":
                    d = dict(qname=aln.query_name, is_read1=bool(aln.is_read1),
                             is_read2=bool(aln.is_read2), mate_start=None,
                             is_proper=bool(aln.is_proper_pair),
                             tlen=int(aln.template_length) if aln.template_length else None,
                             strand="-" if aln.is_reverse else "+")
                    try:
                        d["mate_start"] = int(aln.mate.reference_start) if aln.mate else None
                    except Exception:
                        pass
                    try:
                        d["mate_start_tag"] = int(aln.get_tag("MS"))
                    except Exception:
                        pass
                    alt_qnames.append(d)
        out[tag] = dict(pos_counts=pos_counts, alt_qnames=alt_qnames)
        bam.close()
    prev = {}
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0286/custom_features.json") as fh:
        try:
            prev = json.load(fh)
        except Exception:
            pass
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0286/context_features.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)

    # print focused slice: positions with any non-majority base or counts
    for tag in ("tumor", "normal"):
        print(f"=== {tag} ===")
        for p in sorted(out[tag]["pos_counts"], key=int):
            c = out[tag]["pos_counts"][p]
            tot = sum(c.values())
            maj = max(c, key=c.get)
            minor = {b: n for b, n in c.items() if b != maj and n > 0}
            if minor or maj not in "ACGT":
                print(f"  {p} tot={tot} {dict(c)}")
        print(f"  alt reads: {json.dumps(out[tag]['alt_qnames'], default=str)}")


def context_counts_summary(o):
    return {}

if __name__ == "__main__":
    main()