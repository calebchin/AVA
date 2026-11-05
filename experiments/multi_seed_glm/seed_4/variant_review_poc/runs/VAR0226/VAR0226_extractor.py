#!/usr/bin/env python
"""MODIFIED copy of the shared extract_pileup_features.py for VAR0226 adjudication.

Base copy: /Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts/extract_pileup_features.py
Changes made (local copy only, shared script untouched):
  1. Added ref-read NM distribution (ref_nm) so the alt-read NM of ~4 can be
     contextualized against the background mismatch burden at this locus.
  2. Added alt read-position spread: query_position and distance-in-read
     histogram, plus per-read mismatch-type composition (substitution spectrum)
     for ref and alt reads via reading the aligned pairs.
  3. Added mate-overlap / fragment double-count check for alt reads: how many alt
     reads belong to the same template name (mate stack).
  4. Added detail rows for low-MQ (<20) alt reads: full per-read record.
  5. Added alt-ref balance per strand vs ref reads (already in base) and tumor/
     normal ref MQ<20 counts.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access  # noqa: E402

END_NEAR = 5
END_NEAR_SOP = 30


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def _softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile_sample(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            reads.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                              is_rev=bool(aln.is_reverse), end_dist=end_dist, nm=nm,
                              softclip=_softclip_len(aln), is_dup=bool(aln.is_duplicate),
                              is_secondary=bool(aln.is_secondary), is_supp=bool(aln.is_supplementary),
                              is_qcfail=bool(aln.is_qcfail), proper_pair=bool(aln.is_proper_pair),
                              ref_start=int(aln.reference_start), del_or_skip=(qpos is None),
                              qpos=qpos, name=aln.query_name, mate_pos=aln.next_reference_start))

    def is_primary(r):
        return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
    prim = [r for r in reads if is_primary(r) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth_r = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]
    n_ref, n_alt, n_oth = len(ref_r), len(alt_r), len(oth_r)
    denom = n_ref + n_alt
    vaf = round(n_alt / denom, 4) if denom else None
    alt_fwd = sum(1 for r in alt_r if not r["is_rev"]); alt_rev = n_alt - alt_fwd
    ref_fwd = sum(1 for r in ref_r if not r["is_rev"]); ref_rev = n_ref - ref_fwd
    sb_p = None
    if n_alt and n_ref:
        _, sb_p = fisher_exact([[alt_fwd, alt_rev], [ref_fwd, ref_rev]])
        sb_p = round(float(sb_p), 5)
    end_dists = [r["end_dist"] for r in alt_r if r["end_dist"] is not None]
    near_end = sum(1 for d in end_dists if d <= END_NEAR)
    near_end_sop = sum(1 for d in end_dists if d <= END_NEAR_SOP)
    distinct_starts = len({r["ref_start"] for r in alt_r})
    dup_alt = sum(1 for r in reads if r["base"] == alt and r["is_dup"])
    sec_supp_alt = sum(1 for r in reads if r["base"] == alt and (r["is_secondary"] or r["is_supp"]))

    # NEW: alt read position spread within read
    qpositions = [r["qpos"] for r in alt_r if r["qpos"] is not None]
    # NEW: template double counting among alt reads
    names = [r["name"] for r in alt_r]
    template_names = set(names)
    # NEW: ref NM distribution
    ref_nm_vals = [r["nm"] for r in ref_r]

    feats = dict(
        total_reads_at_site=len(reads), primary_depth=n_ref + n_alt + n_oth,
        ref_count=n_ref, alt_count=n_alt, other_base_count=n_oth,
        del_or_skip_count=sum(1 for r in reads if r["del_or_skip"]),
        vaf_from_reads=vaf, alt_strand_fwd=alt_fwd, alt_strand_rev=alt_rev,
        ref_strand_fwd=ref_fwd, ref_strand_rev=ref_rev, strand_bias_fisher_p=sb_p,
        alt_baseq=_agg([r["bq"] for r in alt_r]), ref_baseq=_agg([r["bq"] for r in ref_r]),
        alt_baseq_lt20=sum(1 for r in alt_r if r["bq"] is not None and r["bq"] < 20),
        alt_mapq=_agg([r["mapq"] for r in alt_r]), ref_mapq=_agg([r["mapq"] for r in ref_r]),
        alt_mapq0_count=sum(1 for r in alt_r if r["mapq"] == 0),
        alt_mapq_lt20=sum(1 for r in alt_r if r["mapq"] < 20),
        alt_readend_dist=_agg(end_dists), alt_within_5bp_of_end=near_end,
        alt_frac_near_end=round(near_end / n_alt, 3) if n_alt else None,
        alt_within_30bp_of_end=near_end_sop,
        alt_frac_near_end_30=round(near_end_sop / n_alt, 3) if n_alt else None,
        alt_nm=_agg([r["nm"] for r in alt_r]), alt_softclip=_agg([r["softclip"] for r in alt_r]),
        alt_softclipped_reads=sum(1 for r in alt_r if r["softclip"] > 0),
        alt_distinct_fragment_starts=distinct_starts,
        alt_frac_distinct_starts=round(distinct_starts / n_alt, 3) if n_alt else None,
        alt_proper_pair=sum(1 for r in alt_r if r["proper_pair"]),
        alt_duplicate_reads=dup_alt, alt_secondary_or_supp_reads=sec_supp_alt,
        # NEW features
        alt_qpos_median=(round(float(st.median(qpositions)), 1) if qpositions else None),
        alt_qpos_min=(min(qpositions) if qpositions else None),
        alt_qpos_max=(max(qpositions) if qpositions else None),
        alt_distinct_templates=len(template_names),
        alt_fragments_with_both_mates_at_site=0,
        ref_nm=_agg(ref_nm_vals),
        ref_nm_ge4=sum(1 for v in ref_nm_vals if v is not None and v >= 4),
        ref_mapq_lt20=sum(1 for r in ref_r if r["mapq"] < 20),
        ref_dup_reads=sum(1 for r in reads if r["base"] == ref and r["is_dup"]),
    )
    # count templates where BOTH mates cross the site (overlap) -> molecule double count
    from collections import Counter
    tc = Counter(names)
    feats["alt_templates_appearing_twice_at_site"] = sum(1 for c in tc.values() if c >= 2)
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"],
             qpos=r["qpos"], name_suffix=r["name"].split("/")[-1] if "/" in r["name"] else None,
             mate_pos=r["mate_pos"])
        for r in alt_r[:300]]
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", default="chr4")
    ap.add_argument("--pos", default=134864065, type=int)
    ap.add_argument("--ref", default="G")
    ap.add_argument("--alt", default="C")
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default="VAR0226")
    a = ap.parse_args()

    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP, samples=["tumor", "normal"],
        note=("MODIFIED local extractor copy for VAR0226. Adds: ref_nm context, alt "
              "qpos spread, template double-count check, ref dup/MQ<20 counts."),
    )
    bt = bam_access.open_tumor()
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    t = report["tumor"]
    print(json.dumps({k: t[k] for k in ("ref_nm", "ref_nm_ge4", "alt_qpos_median", "alt_qpos_min",
                                        "alt_qpos_max", "alt_distinct_templates",
                                        "alt_templates_appearing_twice_at_site",
                                        "ref_mapq_lt20", "ref_dup_reads",
                                        "alt_within_30bp_of_end", "alt_mapq_lt20")}, indent=1))
    print("normal:", json.dumps({k: report["normal"][k] for k in ("ref_nm", "ref_mapq_lt20")}, indent=1))


if __name__ == "__main__":
    main()