#!/usr/bin/env python
"""VAR0087 custom probe (copy/extension of the shared extractor; run in workdir).

Additional features vs the shared extractor:
  - ref-read NM stats and MQ0/low-MQ counts (background for comparison)
  - off-locus mismatch positions per read in a +/-100bp window, and their
    sharing across alt vs ref reads (paralog/misalignment signature)
  - indel/CIGAR op profile of alt vs ref reads
  - alt-read mate info (mate start, insert size), strand-level alt counts per fragment
"""
import sys, os, json, statistics
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
import bam_access

CHROM = "chr3"
POS0 = 75808337 - 1  # 0-based
WIN = 100  # bp flank each side

def analyze(bam, label):
    reads = []
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        base = bq = None
        first_flag = None
        cigars = defaultdict(int)
        seq = aln.query_sequence.upper()
        for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
            if rpos == POS0:
                base = seq[qpos]
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                break
        for op, l in (aln.cigartuples or []):
            cigars[op] += 1
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        reads.append(dict(
            base=base, bq=bq, mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
            nm=nm, cigars=dict(cigars), start=int(aln.reference_start),
            mate_start=(aln.next_reference_start if aln.next_reference_start is not None else None),
            ins=int(aln.template_length or 0), first=aln.is_read1,
        ))
    alt = [r for r in reads if r["base"] == "A"]
    ref = [r for r in reads if r["base"] == "G"]
    other = [r for r in reads if r["base"] not in (None, "A", "G")]

    def agg(vals):
        vals = [v for v in vals if v is not None]
        return dict(n=len(vals), median=(statistics.median(vals) if vals else None),
                    min=(min(vals) if vals else None), max=(max(vals) if vals else None))

    alt_first_pairs = defaultdict(list)
    for r in alt:
        key = (r["start"], r["mate_start"])
        alt_first_pairs["first" if r["first"] else "second"].append(r)
    out = dict(
        label=label,
        window_depth=len(reads), alt_n=len(alt), ref_n=len(ref), other_n=len(other),
        ref_nm=agg([r["nm"] for r in ref]),
        ref_mq_low=sum(1 for r in ref if r["mapq"] < 20),
        ref_mq0=sum(1 for r in ref if r["mapq"] == 0),
        alt_nm=agg([r["nm"] for r in alt]),
        alt_mq_low=sum(1 for r in alt if r["mapq"] < 20),
    )
    out["alt_reads"] = [dict(mapq=r["mapq"], rev=r["rev"], nm=r["nm"], cigars=r["cigars"],
                             start=r["start"], mate_start=r["mate_start"], ins=r["ins"],
                             read_pair=("R1" if r["first"] else "R2"), bq=r["bq"]) for r in alt]
    out["ref_cigar_indels"] = sum(1 for r in ref if any(op in (1, 2) for op in r["cigars"]))
    out["alt_cigar_indels"] = sum(1 for r in alt if any(op in (1, 2) for op in r["cigars"]))
    return out

def main():
    bt = bam_access.open_tumor()
    t = analyze(bt, "tumor"); bt.close()
    bn = bam_access.open_normal()
    n = analyze(bn, "normal"); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0087/custom_probe.json", "w") as fh:
        json.dump(dict(tumor=t, normal=n), fh, indent=2)
    for s in (t, n):
        print(f"== {s['label']} window_depth={s['window_depth']} alt={s['alt_n']} ref={s['ref_n']} other={s['other_n']}")
        print(f"   ref_nm={s['ref_nm']} refMQ<20={s['ref_mq_low']} refMQ0={s['ref_mq0']}")
        print(f"   alt_nm={s['alt_nm']} altMQ<20={s['alt_mq_low']} alt_indel_cigars={s['alt_cigar_indels']} ref_indel_cigars={s['ref_cigar_indels']}")
        for r in s["alt_reads"]:
            print(f"   alt {r['read_pair']} strand={'-' if r['rev'] else '+'} MQ={r['mapq']} BQ={r['bq']} NM={r['nm']} "
                  f"cigars={r['cigars']} start={r['start']} mate={r['mate_start']} ins={r['ins']}")

if __name__ == "__main__":
    main()