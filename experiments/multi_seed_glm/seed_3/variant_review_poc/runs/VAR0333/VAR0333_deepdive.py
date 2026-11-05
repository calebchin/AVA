#!/usr/bin/env python
"""Custom deep-dive for VAR0333 (copy of shared extractor logic, extended):
- per-read full mismatch profile (all mismatches within +/- 50bp of the locus)
- ref-read NM distribution at this locus (is alt-read NM unusual?)
- neighbor-base context (sequence around locus, any nearby indel events)
- alt-mismatch position distribution within reads (end clustering of errors)
Read-only: only opens the two alignment files via bam_access.
"""
import json, sys, statistics as st
import pysam, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr14", 84553147, "G", "T"
POS0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0333/deepdive.json"

def profile(bam, name):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                rows.append(dict(kind="delskip"))
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            # walking-mismatch window: reference positions aligned nearby
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            mism = {}
            for rp in range(POS0 - 50, POS0 + 51):
                q = aln.get_reference_positions().index(rp) if rp in aln.get_reference_positions() else None
                if q is None:
                    continue
                qb = aln.query_sequence[q].upper()
                # reference base unknown to us (no fasta access); infer consensus later
                mism[rp] = (qb, int(aln.query_qualities[q]) if aln.query_qualities else None, q)
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=bool(aln.is_reverse), qpos=qpos, qlen=aln.query_length,
                             start=int(aln.reference_start), end=int(aln.reference_end),
                             nm=nm, cigar=aln.cigarstring, mism=mism,
                             mate_dist=abs(aln.template_length),
                             kind=base))
    return rows

def main():
    report = {}
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    for name, bam in (("tumor", bt), ("normal", bn)):
        rows = profile(bam, name)
        report[name] = rows
    bt.close(); bn.close()

    # consensus reference base at +/-30 from pileup of all reads (per position)
    def consensus(rows, name):
        import collections
        pos_counts = {}
        for r in rows:
            if r.get("kind") == "delskip":
                continue
            for rp, (qb, bq, q) in r["mism"].items():
                # weight only with decent bq > 20
                if bq is not None and bq >= 20:
                    pos_counts.setdefault(rp, collections.Counter())[qb] += 1
        return {str(rp): c.most_common(2) for rp, c in sorted(pos_counts.items())}
    report["_reference_consensus_window"] = consensus(report["tumor"], "tumor")

    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=1)
    # console summary
    for name in ("tumor", "normal"):
        rows = [r for r in report[name] if r.get("kind") not in ("delskip",)]
        alt_rows = [r for r in rows if r["base"] == ALT]
        ref_rows = [r for r in rows if r["base"] == REF]
        print(f"== {name}: n={len(rows)} alt={len(alt_rows)} ref={len(ref_rows)}")
        print("  ref NM:", sorted([r["nm"] for r in ref_rows])[:200])
        for r in alt_rows:
            print(f"  ALT read strand={'-' if r['rev'] else '+'} bq={r['bq']} mapq={r['mapq']} nm={r['nm']} "
                  f"start={r['start']} len={r['qlen']} qpos={r['qpos']} mate={r['mate_dist']}")
            # print mismatches relative to inferred consensus, only where this read differs from consensus
            diffs = []
            for rp, (qb, bq, q) in sorted(r["mism"].items()):
                cons = report["_reference_consensus_window"].get(str(rp))
                if cons and qb != cons[0][0]:
                    diffs.append((rp - POS0, qb, cons[0][0], bq))
            frac = round(r["qpos"] / max(1, r["qlen"]), 2)
            print(f"    rel_pos={frac} diffs_vs_consensus={diffs}")

if __name__ == "__main__":
    main()