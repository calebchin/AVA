#!/usr/bin/env python
"""Follow-up: for each alt-fragment at chr12:13849848, fetch BOTH mates and report
each read's base, BQ and MAPQ at the locus. Also tabulate ref-read fragments whose
base disagrees across mates, as a baseline for the natural overlap-disagreement rate.
"""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr12", 13849848
POS0 = POS1 - 1


def reads_at_site(bam):
    out = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            b = bq = None
            if pr.query_position is not None and a.query_sequence is not None:
                b = a.query_sequence[pr.query_position].upper()
                bq = int(a.query_qualities[pr.query_position]) if a.query_qualities else None
            out.setdefault(a.query_name, []).append(dict(
                read=(not a.is_read2), base=b, bq=bq, mapq=int(a.mapping_quality),
                is_rev=a.is_reverse, dup=a.is_duplicate,
                qpos=pr.query_position, qlen=a.query_length,
                start=int(a.reference_start)))
    return out


def main():
    bt = bam_access.open_tumor()
    t = reads_at_site(bt)
    bn = bam_access.open_normal()
    n = reads_at_site(bn)
    bt.close(); bn.close()

    for tag, site in (("TUMOR", t), ("NORMAL", n)):
        frags = {}
        for qn, rs in site.items():
            frags.setdefault(qn, {})
            for r in rs:
                frags[qn][("r1" if r["read"] else "r2")] = r
        alt_frags = {qn: f for qn, f in frags.items()
                     if any(r["base"] not in (None, "C") for r in f.values())}
        print(f"== {tag}: fragments={len(frags)} fragments_with_alt_base={len(alt_frags)}")
        discord = 0; both_alt = 0; agree = 0; single_mate = 0
        for qn, f in sorted(alt_frags.items()):
            parts = []
            for k in sorted(f):
                r = f[k]
                parts.append(f"{k}:{r['base']}(BQ{r['bq']},MQ{r['mapq']},{'-' if r['is_rev'] else '+'},dup={r['dup']},start={r['start']})")
            bases = [r["base"] for r in f.values()]; nb = len(f)
            print(f"   {qn}  " + " | ".join(parts))
            if nb == 1:
                single_mate += 1
            else:
                if len(set(bases)) > 1:
                    discord += 1
                else:
                    agree += 1
                if all(b == "G" for b in bases):
                    both_alt += 1
        print(f"   alt frags: both-mates-alt={both_alt} mates-agree(ref)={agree} mates-disagree={discord} single-mate={single_mate}")
        # baseline disagreement rate among ref-only fragments
        ref_frags = {qn: f for qn, f in frags.items() if len(f) == 2
                     and all(r["base"] == "C" for r in f.values())}
        ndis_ref = 0
        for qn, f in frags.items():
            bases = {r["base"] for r in f.values() if r["base"] is not None}
            if len(f) == 2 and len(bases) > 1:
                ndis_ref += 1
        two_mate = sum(1 for f in frags.values() if len(f) == 2)
        print(f"   all fragments: two-mate-pileup={two_mate} disagreeing_two-mate_fragments_total={ndis_ref}")


if __name__ == "__main__":
    main()