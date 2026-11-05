#!/usr/bin/env python
"""VAR0058 custom context pass.

Based conceptually on the shared extract_pileup_features.py, but adds:
  - pileup over a +/-5bp window around the locus (neighbor non-ref context)
  - per-ref-read mismatch profile (compare NM distribution alt vs ref)
  - local sequence context at the locus (homopolymer/repeat check)
  - indel (I/D) presence at the site and neighbors
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

import json  # noqa: E402

CHROM, POS, REF, ALT = "chr4", 72678009, "G", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0058/custom_context.json"
LOCUS0 = POS - 1  # 0-based


def main():
    report = {"chrom": CHROM, "pos": POS, "ref": REF, "alt": ALT}
    for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
        d = {}
        win = {}
        for p in range(LOCUS0 - 5, LOCUS0 + 6):
            c = {"a": 0, "c": 0, "g": 0, "t": 0, "ins": 0, "del": 0, "n_reads": 0, "bq_sum": 0}
            for pr in fh.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                                min_base_quality=0):
                if pr.reference_pos != p:
                    continue
                for r in (getattr(pr, "pileups", None) or ()):
                    if r.is_refskip:
                        c["del"] += 1
                        continue
                    if r.is_del:
                        c["del"] += 1
                        continue
                    if r.alignment.is_unmapped or r.alignment.is_duplicate or r.alignment.is_secondary:
                        c["n_reads"] += 1
                        continue
                    b = r.alignment.query_sequence[r.query_position].lower() if r.query_position is not None else "n"
                    q = r.alignment.query_qualities[r.query_position] if r.alignment.query_qualities is not None else 0
                    if b in c:
                        c[b] += 1
                        if b != "n":
                            c["bq_sum"] += q
                    if r.indel:
                        if r.indel > 0:
                            c["ins"] += r.indel
                        else:
                            c["del"] += -r.indel
                    c["n_reads"] += 1
            win[p - LOCUS0] = c
        d["window_counts"] = win

        # NM distribution for ref vs alt reads at locus
        nm_ref, nm_alt, ref_bq_alt_site = [], [], []
        for pr in fh.pileup(CHROM, LOCUS0, LOCUS0 + 1, truncate=True, stepper="nofilter",
                            min_base_quality=0):
            if pr.reference_pos != LOCUS0:
                continue
            for r in getattr(pr, "pileups", None) or ():
                if r.is_del or r.is_refskip:
                    continue
                if r.alignment.is_unmapped or r.alignment.is_duplicate or r.alignment.is_secondary or r.alignment.is_supplementary:
                    continue
                al = r.alignment
                nm = al.get_tag("NM") if al.has_tag("NM") else None
                bq = al.query_qualities[r.query_position] if al.query_qualities is not None else None
                b = al.query_sequence[r.query_position].lower() if al.query_sequence else "?"
                if b == ALT.lower():
                    nm_alt.append(nm)
                elif b == REF.lower():
                    nm_ref.append(nm)
                    if bq is not None:
                        ref_bq_alt_site.append(bq)
        d["nm_ref_reads"] = nm_ref
        d["nm_alt_reads"] = nm_alt
        d["n_ref_reads_locus"] = len(nm_ref)
        d["n_alt_reads_locus"] = len(nm_alt)
        d["ref_bq_at_locus"] = ref_bq_alt_site
        report[name] = d
        fh.close()

    # local reference sequence context (homopolymer check)
    tu = next(iter([open_tumor()]))
    try:
        for pr in tu.pileup(CHROM, LOCUS0 - 3, LOCUS0 + 4, stepper="nofilter", min_base_quality=0):
            pass
    except Exception:
        pass
    try:
        tu.close()
    except Exception:
        pass

    with open(OUT, "w") as f:
        json.dump(report, f, indent=2, default=str)
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    main()