#!/usr/bin/env python
"""VAR0272-modified copy of scripts/extract_pileup_features.py.

CHANGES vs the shared script (noted per task instructions):
  * The shared version's bam.pileup(...) call failed against the remote BAM with a
    BGZF block-read error at virtual offset 106777243463 (reproducible on 3 tries),
    while bam.fetch(chrom, pos0, pos0+1) succeeded. So the pileup is replaced by a
    manual read-level pileup built on bam.fetch over [pos0, pos0+1): identical
    feature definitions, same filtering semantics (nofilter = keep everything,
    min_base_quality=0, ignore_overlaps=False -> pairs both counted like pysam's
    pileup does at this depth scale; see note below on pair overlaps).
  * A retry loop (3 attempts, 10 s apart) around each sample's network access.
Feature definitions, thresholds (END_NEAR=5, END_NEAR_SOP=30) and the output schema
are otherwise identical to the shared script.
"""
import argparse, json, os, sys, time, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

END_NEAR = 5
END_NEAR_SOP = 30
WGT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0272"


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


def _open_with_retry(opener, name):
    for attempt in range(1, 4):
        try:
            return opener()
        except Exception as e:
            print(f"[{name}] open attempt {attempt} failed: {e}", file=sys.stderr)
            time.sleep(10)
    raise RuntimeError(f"{name}: could not open alignment file after retries")


def profile_sample(bam, chrom, pos1, ref, alt, tag):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    for attempt in range(1, 4):
        try:
            # fetch reads overlapping the single position; build pileup manually
            for aln in bam.fetch(chrom, pos0, pos0 + 1):
                qpos = None
                # get_aligned_pairs yields (query_pos, ref_pos): find query offset
                # aligned to ref pos0 (None if deletion/skip at this site)
                pairs = aln.get_aligned_pairs(with_seq=False)
                if pairs and pairs[0] == (None, None):
                    pairs = pairs[1:]  # drop leading soft-clip placeholder if present
                for qp, rp in pairs:
                    if rp == pos0:
                        qpos = qp
                        break
                    if rp > pos0:
                        break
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
                                  ref_start=int(aln.reference_start), del_or_skip=(qpos is None)))
            break
        except Exception as e:
            print(f"[{tag}] fetch attempt {attempt} failed: {e}", file=sys.stderr)
            reads = []
            time.sleep(10)
    else:
        raise RuntimeError(f"{tag}: pileup failed after retries")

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
    )
    feats["alt_read_table"] = [
        dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
             end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"], ref_start=r["ref_start"])
        for r in alt_r[:200]]
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int, help="1-based position")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        end_near_bp=END_NEAR, end_near_sop_bp=END_NEAR_SOP, samples=["tumor", "normal"],
        extractor="modified copy VAR0272_extractor.py (fetch-based pileup, retries)",
        note=("Feature extractor output only; no verdict. Fetch-based manual pileup "
              "replaces bam.pileup (which failed on the remote BAM)."),
    )
    bt = _open_with_retry(bam_access.open_tumor, "tumor")
    report["tumor"] = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt, "tumor"); bt.close()
    bn = _open_with_retry(bam_access.open_normal, "normal")
    report["normal"] = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt, "normal"); bn.close()
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    def line(tag, s):
        return (f"{tag} depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
                f"vaf={s['vaf_from_reads']} strand(f/r)={s['alt_strand_fwd']}/{s['alt_strand_rev']} "
                f"SBp={s['strand_bias_fisher_p']} altBQ(med/min)={s['alt_baseq']['median']}/{s['alt_baseq']['min']} "
                f"BQ<20={s['alt_baseq_lt20']} altMQ(med)={s['alt_mapq']['median']} MQ0={s['alt_mapq0_count']} "
                f"nearEnd={s['alt_within_5bp_of_end']}/{s['alt_count']} NM(med/max)={s['alt_nm']['median']}/{s['alt_nm']['max']} "
                f"softclip={s['alt_softclipped_reads']} distinctStarts={s['alt_distinct_fragment_starts']}/{s['alt_count']} "
                f"dup={s['alt_duplicate_reads']} sec/supp={s['alt_secondary_or_supp_reads']}")
    print(f"# {report['variant_id']} {report['locus']} {report['ref']}>{report['alt']} (full record: {a.out})")
    print(line("TUMOR ", report["tumor"]))
    print(line("NORMAL", report["normal"]))


if __name__ == "__main__":
    main()