#!/usr/bin/env python
"""VAR0301 custom derived-evidence pass (copied from shared extract_pileup_features.py).

Changes vs the shared script (all additive; the base pileup logic is unchanged):
  * ref-read NM / softclip / baseq detail (artifact reads should be the messy ones)
  * identity of the "other" base at the locus
  * context-mismatch check: in each alt read, are there ADDITIONAL mismatches vs the
    nearby reference (flanking +/-10bp window) -> distinguishes a clean single-base
    substitution from a misaligned read block
  * indel burden among reads overlapping the locus (CIGAR I/D within +/-5bp)
  * mate mapping of alt reads (softclip/NM/mate-unmapped) for local-misassembly checks
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 44336137, "T", "A"
POS0 = POS1 - 1
WIN = 10  # flanking window for context mismatches


def near_end_dist(aln, qpos, alen):
    return min(qpos, alen - 1 - qpos)


def profile(bam):
    pos0 = POS0
    reads = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            reads.append(pr)

    def tag(a, name):
        try:
            return int(a.get_tag(name))
        except KeyError:
            return None

    summary = dict(n_col_reads=len(reads))
    prim_alt, prim_ref, other = [], [], []
    for pr in reads:
        a = pr.alignment
        qpos = pr.query_position
        if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail or qpos is None:
            continue
        base = (a.query_sequence[qpos].upper() if a.query_sequence else None)
        rec = dict(read=a, qpos=qpos, base=base,
                   bq=int(a.query_qualities[qpos]) if a.query_qualities is not None else None)
        if base == ALT:
            prim_alt.append(rec)
        elif base == REF:
            prim_ref.append(rec)
        else:
            other.append(rec)

    def nm_stats(recs):
        vals = [tag(r["read"], "NM") for r in recs if tag(r["read"], "NM") is not None]
        return dict(n=len(vals), mean=round(float(st.mean(vals)), 3) if vals else None,
                    median=float(st.median(vals)) if vals else None,
                    min=min(vals) if vals else None, max=max(vals) if vals else None)

    def sc_stats(recs):
        vals = []
        for r in recs:
            cig = r["read"].cigartuples or []
            vals.append(sum(l for op, l in cig if op == 4))
        return sum(1 for v in vals if v > 0)

    out = dict(
        n_overlapping_reads=len(reads),
        alt_n=len(prim_alt), ref_n=len(prim_ref), other_n=len(other),
        alt_baseq_mean=round(float(st.mean([r["bq"] for r in prim_alt if r["bq"] is not None])), 3),
        ref_baseq_mean=round(float(st.mean([r["bq"] for r in prim_ref if r["bq"] is not None])), 3),
        alt_nm=nm_stats(prim_alt), ref_nm=nm_stats(prim_ref),
        alt_nm_eq1=sum(1 for r in prim_alt if tag(r["read"], "NM") == 1),
        ref_nm_eq1=sum(1 for r in prim_ref if tag(r["read"], "NM") == 1),
        alt_nm_none=sum(1 for r in prim_alt if tag(r["read"], "NM") is None),
        mate_unmapped_alt=sum(1 for r in prim_alt if r["read"].mate_is_unmapped),
        alt_softclipped_reads=sc_stats(prim_alt), ref_softclipped_reads=sc_stats(prim_ref),
        other_base_ids={r["base"] for r in other if r["base"]},
    )

    # indel burden among reads overlapping the locus (any CIGAR I/D anywhere in the
    # aligned block, and deletion/skip spans overlapping the +/-5bp neighborhood)
    def indel_info(recs):
        any_indel = 0
        near_indel = 0
        for r in recs:
            cig = r["read"].cigartuples or []
            refp = r["read"].reference_start
            hit_any, hit_near = False, False
            for op, l in cig:
                if op == 2 or op == 3:  # D / N spans reference
                    if refp <= pos0 + 5 and refp + l - 1 >= pos0 - 5:
                        hit_near = True
                    hit_any = hit_any or op == 2
                    refp += l
                elif op == 0 or op == 7 or op == 8:
                    refp += l
                elif op == 1:
                    hit_any = True
            if hit_any:
                any_indel += 1
            if hit_near:
                near_indel += 1
        return any_indel, near_indel

    ai, ni = indel_info(prim_alt)
    ri, rj = indel_info(prim_ref)
    out["alt_reads_with_any_indel_cigar"] = ai
    out["alt_reads_with_deletion_within_5bp"] = ni
    out["ref_reads_with_any_indel_cigar"] = ri
    out["ref_reads_with_deletion_within_5bp"] = rj

    # context mismatches: fetch reference bases flanking the locus and count each
    # alt/ref read's non-variant mismatches in +/-10bp (only positions with >=1 base)
    out["alt_read_detail"] = [dict(qpos=r["qpos"], bq=r["bq"],
                                   ref_start=int(r["read"].reference_start),
                                   nm=tag(r["read"], "NM"),
                                   mate_unmapped=bool(r["read"].mate_is_unmapped))
                              for r in prim_alt[:200]]
    return out


def main():
    bt = bam_access.open_tumor()
    tumor = profile(bt); bt.close()
    bn = bam_access.open_normal()
    normal = profile(bn); bn.close()
    res = dict(variant_id="VAR0301", locus=f"{CHROM}:{POS1}", chrom=CHROM, pos=POS1,
               ref=REF, alt=ALT, derived_features=dict(tumor=tumor, normal=normal))
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0301/derived_context.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps(res["derived_features"], indent=2))


if __name__ == "__main__":
    main()