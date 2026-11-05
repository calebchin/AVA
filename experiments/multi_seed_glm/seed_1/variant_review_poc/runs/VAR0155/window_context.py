#!/usr/bin/env python
"""VAR0155 window-context pass: single spanning pileup over +/-30 bp.

For each position: consensus (majority) base, count of each non-consensus base,
and whether those mismatching reads are the 6 tumor alt reads (VAR0155-A carriers).
Reference base per position = majority base among >=20 high-BQ reads (consensus proxy).
"""
import json, sys
import pysam
from collections import defaultdict, Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, ALT_BASE = "chr5", 30647180, "A"
POS0 = POS1 - 1
WIN = 30
MIN_BQ = 20  # ignore low-BQ bases for consensus

def profile(bam, is_tumor):
    pos_data = defaultdict(lambda: defaultdict(list))
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else 0
            pos_data[p][b].append((bq, aln.query_name, bool(aln.is_reverse)))

    rows = {}
    alt_qnames = set()
    if POS0 in pos_data and ALT_BASE in pos_data[POS0] and is_tumor:
        alt_qnames = {q for _, q, _ in pos_data[POS0][ALT_BASE]}

    for p in sorted(pos_data):
        d = pos_data[p]
        # consensus from min-BQ20 bases only
        cov_hi = sum(len(v) for k, v in d.items())
        hi = {k: [x for x in v if x[0] >= MIN_BQ] for k, v in d.items()}
        consensus = max(hi.items(), key=lambda kv: len(kv[1]))[0] if cov_hi else None
        entry = dict(consensus=consensus, coverage=cov_hi, mismatches={})
        for b, lst in d.items():
            if b == consensus:
                continue
            entry["mismatches"][b] = dict(
                n=len(lst),
                mean_bq=round(sum(x[0] for x in lst) / len(lst), 1),
                in_tumor_alt_reads_tumor=sum(1 for _, q, _ in lst if q in alt_qnames),
                n_rev=sum(1 for _, _, r in lst if r),
            )
        rows[p + 1] = entry
    return rows, alt_qnames

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    trows, tq = profile(bt, True)
    nrows, nq = profile(bn, False)

    out = dict(locus=f"{CHROM}:{POS1}", window=[POS1 - WIN, POS1 + WIN],
               tumor_window=trows, normal_window=nrows,
               tumor_alt_qnames=sorted(tq), normal_alt_qnames=sorted(nq))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0155/custom_features.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)

    print("tumor alt qnames:", sorted(tq))
    print("normal alt qnames:", sorted(nq))
    print("consensus context +/-30 (consensus base, coverage):")
    ctx = "".join((trows.get(p, {}).get("consensus") or ".") for p in range(POS0 - WIN, POS0 + WIN + 1))
    print("  " + ctx)
    print("positions with non-consensus bases in tumor (excluding the locus itself):")
    for p in range(POS0 - WIN, POS0 + WIN + 1):
        if p == POS0:
            continue
        e = trows.get(p, {})
        if e.get("mismatches"):
            mm = e["mismatches"]
            tot = sum(v["n"] for v in mm.values())
            if tot >= 2:
                s = ", ".join(f"{b}:n{v['n']} bq~{v['mean_bq']} altreads{v['in_tumor_alt_reads_tumor']} rev{v['n_rev']}" for b, v in mm.items())
                print(f"  {p} ({e['consensus']}): total_mm={tot}  {s}")
    print("positions with non-consensus bases in normal (excluding the locus itself):")
    for p in range(POS0 - WIN, POS0 + WIN + 1):
        if p == POS0:
            continue
        e = nrows.get(p, {})
        if e.get("mismatches"):
            mm = e["mismatches"]
            tot = sum(v["n"] for v in mm.values())
            if tot >= 2:
                s = ", ".join(f"{b}:n{v['n']} bq~{v['mean_bq']} altreads{v['in_tumor_alt_reads_tumor']} rev{v['n_rev']}" for b, v in mm.items())
                print(f"  {p} ({e['consensus']}): total_mm={tot}  {s}")

if __name__ == "__main__":
    main()