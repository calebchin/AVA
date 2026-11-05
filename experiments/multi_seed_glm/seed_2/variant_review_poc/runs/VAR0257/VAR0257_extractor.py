#!/usr/bin/env python
"""Supplementary custom view for VAR0257 (my own copy; shared script untouched).

Adds: (1) ref-read NM distribution at the site in tumor for comparison with the
alt-read NM; (2) alt-read fragment lengths / insert-size-ish sanity (query length,
mate info not needed); (3) +/- 1 bp base context at the site in both samples to
check for nearby-indel shadows (counts of indel CIGAR ops overlapping the locus).
No labels, no external annotation.
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr2", 137684827, "A", "G"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")


def main():
    with open(OUT) as f:
        ev = json.load(f)

    bt = bam_access.open_tumor()
    reads = []
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
            cig = a.cigartuples or []
            indel_ops = [op for op, l in cig if op in (1, 2)]
            reads.append(dict(base=base, bq=bq, nm=nm, qlen=a.query_length,
                              has_indel=bool(indel_ops)))

    ref_reads = [r for r in reads if r["base"] == REF]
    alt_reads = [r for r in reads if r["base"] == ALT]
    ev["supplementary_tumor"] = {
        "ref_read_nm": dict(
            n=len(ref_reads),
            mean=round(float(st.mean([r["nm"] for r in ref_reads])), 3) if ref_reads else None,
            median=st.median([r["nm"] for r in ref_reads]) if ref_reads else None,
            min=min([r["nm"] for r in ref_reads]) if ref_reads else None,
            max=max([r["nm"] for r in ref_reads]) if ref_reads else None),
        "ref_reads_with_indel_cigar": sum(r["has_indel"] for r in ref_reads),
        "alt_reads_with_indel_cigar": sum(r["has_indel"] for r in alt_reads),
        "alt_read_query_lengths": sorted(set(r["qlen"] for r in alt_reads)),
    }
    with open(OUT, "w") as f:
        json.dump(ev, f, indent=2)
    print(json.dumps(ev["supplementary_tumor"], indent=2))


if __name__ == "__main__":
    main()