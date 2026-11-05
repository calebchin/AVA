#!/usr/bin/env python
"""Follow-up: where do the alt reads' local mismatches fall, and do REF reads
in the same +/-10bp window show the same count? Also: alt-read mate info."""
import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT, FLANK = "chr6", 155025113, "C", "T", 10
MINBQ = 25


def consensus(bam):
    out = {}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (POS0 - FLANK <= p <= POS0 + FLANK):
            continue
        c = Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            c[a.query_sequence[pr.query_position].upper()] += 1
        if sum(c.values()) >= 5:
            out[p] = c.most_common(1)[0][0]
    return out


def per_read_local_mm(bam, cons):  # for ALL reads at site: alt and ref
    rows = []
    for a in bam.fetch(CHROM, POS0 - 300, POS0 + 300):
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        b2q = {rp: qp for qp, rp in a.get_aligned_pairs(matches_only=True)}
        if POS0 not in b2q:
            continue
        base = a.query_sequence[b2q[POS0]].upper()
        qual = a.query_qualities
        mm_positions = []
        for rp in sorted(cons):
            qp = b2q.get(rp)
            if qp is None:
                continue
            if qual is not None and qual[qp] < MINBQ:
                continue
            if a.query_sequence[qp].upper() != cons[rp]:
                mm_positions.append(rp - POS0)
        rows.append(dict(base=base, strand=("-" if a.is_reverse else "+"),
                         qname=a.query_name, local_mms=mm_positions,
                         n_local_mm=len(mm_positions), nm=int(a.get_tag("NM")) if a.has_tag("NM") else None))
    return rows


def main():
    bt = bam_access.open_tumor()
    cons_t = consensus(bt)
    rows_t = per_read_local_mm(bt, cons_t)
    alt_t = [r for r in rows_t if r["base"] == ALT]
    ref_t = [r for r in rows_t if r["base"] == REF]
    bt.close()
    bn = bam_access.open_normal()
    cons_n = consensus(bn)
    rows_n = per_read_local_mm(bn, cons_n)
    ref_n = [r for r in rows_n if r["base"] == REF]
    bn.close()

    def hist(rows):
        return dict(Counter(r["n_local_mm"] for r in rows))
    def mm_pos(rows): # aggregate mismatch positions
        c = Counter()
        for r in rows:
            for p in r["local_mms"]:
                c[p] += 1
        return {str(p): c[p] for p in sorted(c)}
    out = dict(
        tumor=dict(consensus={str(p + 1): b for p, b in sorted(cons_t.items())},
                   ref_local_mm_hist=hist(ref_t), alt_local_mm_hist=hist(alt_t),
                   ref_mm_positions=mm_pos(ref_t), alt_mm_positions=mm_pos(alt_t),
                   alt_rows=alt_t, n_ref=len(ref_t),
                   ref_reads_overlapping_locus_with_nm=list(
                       dict(qname=r["qname"], nm=r["nm"], base=r["base"]) for r in ref_t[:5])),
        normal=dict(consensus={str(p + 1): b for p, b in sorted(cons_n.items())},
                    ref_local_mm_hist=hist(ref_n), ref_mm_positions=mm_pos(ref_n),
                    alt_rows=rows_n and [r for r in rows_n if r["base"] == ALT]),
        params=dict(flank=FLANK, min_baseq=MINBQ, consensus_from="pileup most-common"),
    )
    path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0125/local_mm_context.json"
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(dict(
        tumor_ref_local_mm_hist=hist(ref_t),
        tumor_alt_local_mm_hist=hist(alt_t),
        tumor_alt_mm_positions=mm_pos(alt_t),
        tumor_ref_mm_positions=mm_pos(ref_t),
        normal_alt_rows=out["normal"]["alt_rows"],
        normal_ref_local_mm_hist=hist(ref_n),
        consensus_match_t_vs_n=dict(t=str({p: cons_t.get(p) for p in (POS0 - 1, POS0, POS0 + 1)}),
                                    n=str({p: cons_n.get(p) for p in (POS0 - 1, POS0, POS0 + 1)})),
    ), indent=2))
    print("# -> " + path)


if __name__ == "__main__":
    main()