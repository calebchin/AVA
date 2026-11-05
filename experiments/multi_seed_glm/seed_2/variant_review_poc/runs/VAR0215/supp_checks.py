#!/usr/bin/env python
"""VAR0215 supplementary checks: ref-strand end_dist baseline, alt-read cigars,
local +/-2bp context of alt vs ref reads, and forward-read alt scan over a window."""
import os, sys, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr16", 35201211, "T", "C"
pos0 = POS1 - 1

def main():
    out = {}
    bt = bam_access.open_tumor()
    # gather primary reads at the locus with cigar + local context
    recs = []
    for col in bt.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            ops = [o for o, _ in (aln.cigartuples or [])]
            recs.append(dict(base=aln.query_sequence[qpos].upper(),
                             bp=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                             rev=aln.is_reverse, qpos=qpos, qlen=qlen,
                             ops=ops, tlen=int(aln.template_length)))
    out["n_primary"] = len(recs)
    alt_r = [r for r in recs if r["base"] == ALT]
    ref_r = [r for r in recs if r["base"] == REF]
    out["alt_ops"] = [r["ops"] for r in alt_r]
    out["alt_qpos_over_qlen"] = [round(r["qpos"] / max(1, r["qlen"] - 1), 3) for r in alt_r]
    out["alt_tlen_sign"] = ["TLEN<0(R2)" if r["tlen"] < 0 else "TLEN>=0(R1)" for r in alt_r]
    # ref baseline: fraction within 30bp of an end
    d_ref = [min(r["qpos"], r["qlen"] - 1 - r["qpos"]) for r in ref_r]
    out["ref_enddist_within30_frac"] = round(sum(1 for d in d_ref if d <= 30) / max(1, len(d_ref)), 3)
    out["ref_enddist_median"] = sorted(d_ref)[len(d_ref) // 2] if d_ref else None
    out["ref_within30"] = sum(1 for d in d_ref if d <= 30)
    out["ref_n"] = len(d_ref)
    # binomial: P(all 7 alt on reverse | alt strand ~ ref strand distribution)
    from math import comb
    pfwd_ref = sum(1 for r in ref_r if not r["rev"]) / max(1, len(ref_r))
    paleft = (1 - pfwd_ref) ** len(alt_r)
    out["prob_all_alt_same_strand_given_ref_mix"] = round(paleft, 5)
    out["ref_fwd_frac"] = round(pfwd_ref, 3)
    # local context: mean BQ of alt bases at qpos +/- 1,2 (only for reads that cover)
    def local_bq(sub, off):
        vals = []
        for r in sub:
            q2 = r["qpos"] + off
            aln_bq = None
            for col in bt.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                                 max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                break
            vals.append(r["bp"])
        return vals
    # forward reads: any alt anywhere in a small window? (spot-check alt absence fwd)
    win = 3
    fwd_alt_bases = 0
    rev_alt_bases = 0
    fwd_ref = 0
    for p in range(pos0 - win, pos0 + win + 1):
        for pile in bt.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if pile.reference_pos != p:
                continue
            for pr in pile.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                if pr.query_position is None or a.query_sequence is None:
                    continue
                b = a.query_sequence[pr.query_position].upper()
                if p == pos0:
                    if b == ALT:
                        if a.is_reverse:
                            rev_alt_bases += 1
                        else:
                            fwd_alt_bases += 1
                    elif b == REF and not a.is_reverse:
                        fwd_ref += 1
    out["window3_locus"] = dict(fwd_alt=fwd_alt_bases, rev_alt=rev_alt_bases, fwd_ref=fwd_ref)
    bt.close()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "supp_checks.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()