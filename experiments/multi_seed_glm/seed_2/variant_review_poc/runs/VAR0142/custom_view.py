#!/usr/bin/env python
"""Custom view (VAR0142): CIGAR indel context near the candidate locus.

Derived features beyond the shared extractor: for TUMOR and NORMAL, for every
primary non-duplicate read with the site aligned, classify by base at the site
and report the nearest CIGAR insertion/deletion (op, len, ref-distance to the
variant column). Writes a JSON addendum into evidence.json and prints a summary.
"""
import json, sys
sys.path.append("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS = "chr8", 138692120
REF, ALT = "A", "G"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0142/evidence.json"


def fetch_sample(bam, tag, out):
    reads = []
    for a in bam.fetch(CHROM, POS - 1, POS):
        if (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail
                or a.query_sequence is None):
            continue
        qpos = None
        for qp, rp in a.get_aligned_pairs():
            if rp == POS - 1:
                qpos = qp
                break
        if qpos is None:
            continue
        base = a.query_sequence[qpos].upper()
        bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
        # nearest CIGAR indel (ref-distance from the variant column)
        r = a.reference_start
        best = None
        for op, ln in (a.cigartuples or []):
            if op in (1, 2):
                d = abs(r - (POS - 1))
                if best is None or d < best[2]:
                    best = ("D" if op == 2 else "I", ln, d)
            if op in (0, 2, 3):
                r += ln
        n_ops = {0: 0, 1: 0, 2: 0, 4: 0}
        for op, _ in (a.cigartuples or []):
            if op in n_ops:
                n_ops[op] += 1
        reads.append(dict(base=base, bq=bq, mapq=int(a.mapping_quality),
                          cigar_ops=n_ops, nearest_indel=best,
                          is_rev=bool(a.is_reverse), ref_start=int(a.reference_start),
                          read_len=int(a.query_length or len(a.query_sequence))))
    summary = {}
    for b in (REF, ALT):
        grp = [r for r in reads if r["base"] == b]
        bqs = sorted(r["bq"] for r in grp if r["bq"] is not None)
        summary[b] = dict(
            n=len(grp),
            any_indel_reads=sum(1 for r in grp if r["nearest_indel"] is not None),
            indel_within_25bp=sum(1 for r in grp
                                  if r["nearest_indel"] and r["nearest_indel"][2] <= 25),
            indel_within_10bp=sum(1 for r in grp
                                  if r["nearest_indel"] and r["nearest_indel"][2] <= 10),
            total_indel_ops=sum(r["cigar_ops"][1] + r["cigar_ops"][2] for r in grp),
            bq_median=(bqs[len(bqs) // 2] if bqs else None),
        )
    out[tag] = dict(summary=summary,
                    alt_reads=sorted([r for r in reads if r["base"] == ALT],
                                     key=lambda r: r["ref_start"]))
    return out


def main():
    try:
        bt, bn = open_tumor(), open_normal()
        out = fetch_sample(bt, "tumor", {})
        out = fetch_sample(bn, "normal", out)
        bt.close(); bn.close()
    except Exception as e:  # noqa: BLE001
        print("FAILED custom view:", e)
        sys.exit(1)
    report = json.load(open(OUT))
    report["custom_indel_context"] = out
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        print(tag, json.dumps(out[tag]["summary"]))
        for r in out[tag]["alt_reads"]:
            print("  alt", r["ref_start"], "+" if not r["is_rev"] else "-",
                  "BQ", r["bq"], "MQ", r["mapq"], "ops", r["cigar_ops"],
                  "nearestIndel", r["nearest_indel"])


if __name__ == "__main__":
    main()