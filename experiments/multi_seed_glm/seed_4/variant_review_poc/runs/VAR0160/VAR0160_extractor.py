#!/usr/bin/env python
"""Modified copy of scripts/extract_pileup_features.py for VAR0160 only.

Changes vs the shared script:
  * adds the REF-read NM distribution and REF base-quality distribution in the
    TUMOR (so alt-read NM/BQ can be compared against same-locus background),
  * reports REF reads' strand + distance-to-end context (is the alt signal the
    only thing clustered at read ends, or are all reads there?),
  * adds a +/-2bp neighbor-window error check (bases A/G at position +/-1 in
    both samples) to see whether the site sits in a local error hotspot,
  * adds alt-read CIGAR indel info (indel present near the variant).
Everything else is identical to the shared extractor.
"""
import argparse, json, os, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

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
    ref, alt = ref.upper(), alt.upper()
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
            # indel directly adjacent to this site on this read?
            indel_here = 0
            if aln.cigartuples and qpos is not None:
                cons = 0
                for op, l in aln.cigartuples:
                    if op in (0, 2, 7, 8):
                        cons += l
                    elif op in (1, 2):
                        if abs(cons - qpos) <= 1:
                            indel_here = (op, l)
                            break
                        cons += 0 if op == 2 else -l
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
                              indel=indel_here))

    def prim(r):
        return not (r["is_secondary"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"] or r["del_or_skip"])

    P = [r for r in reads if prim(r)]
    ref_r = [r for r in P if r["base"] == ref]
    alt_r = [r for r in P if r["base"] == alt]
    oth_r = [r for r in P if r["base"] not in (ref, alt) and r["base"] is not None]

    def nm_hist(rs):
        d = {}
        for r in rs:
            d[r["nm"]] = d.get(r["nm"], 0) + 1
        return dict(sorted(d.items()))

    feats = dict(
        n_primary=len(P), n_ref=len(ref_r), n_alt=len(alt_r), n_other=len(oth_r),
        ref_nm_hist=nm_hist(ref_r), alt_nm_hist=nm_hist(alt_r),
        ref_bq=_agg([r["bq"] for r in ref_r]), alt_bq=_agg([r["bq"] for r in alt_r]),
        ref_bq_lt20=sum(1 for r in ref_r if r["bq"] is not None and r["bq"] < 20),
        ref_end_dist=_agg([r["end_dist"] for r in ref_r]),
        ref_within_30bp_of_end=sum(1 for r in ref_r if r["end_dist"] is not None and r["end_dist"] <= 30),
        ref_strand_fwd=sum(1 for r in ref_r if not r["is_rev"]),
        ref_strand_rev=sum(1 for r in ref_r if r["is_rev"]),
        alt_strand_fwd=sum(1 for r in alt_r if not r["is_rev"]),
        alt_strand_rev=sum(1 for r in alt_r if r["is_rev"]),
        alt_distinct_starts=len({r["ref_start"] for r in alt_r}),
        alt_indel_adjacent=sum(1 for r in alt_r if r["indel"]),
        ref_indel_adjacent=sum(1 for r in ref_r if r["indel"]),
        alt_read_table=[dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                             end_dist=r["end_dist"], nm=r["nm"], ref_start=r["ref_start"],
                             indel=r["indel"]) for r in alt_r[:200]],
    )
    return feats


def neighbors(bam, chrom, pos1):
    """Mismatch counts at positions pos-2..pos+2 (0-based internal), same read filters."""
    out = {}
    for p in range(pos1 - 2, pos1 + 3):
        pos0 = p - 1
        counts = {}
        for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                aln, qpos = pr.alignment, pr.query_position
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if qpos is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qpos].upper()
                counts[b] = counts.get(b, 0) + 1
        out[p] = counts
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=a.ref.upper(), alt=a.alt.upper())
    bt = bam_access.open_tumor()
    report["tumor_mod"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    report["tumor_neighbor_mismatch_counts"] = neighbors(bt, a.chrom, a.pos)
    bt.close()
    bn = bam_access.open_normal()
    report["normal_mod"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    report["normal_neighbor_mismatch_counts"] = neighbors(bn, a.chrom, a.pos)
    bn.close()
    if not a.out.endswith(".json"):
        a.out += ".json"
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()