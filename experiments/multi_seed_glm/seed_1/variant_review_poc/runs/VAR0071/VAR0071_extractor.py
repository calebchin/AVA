#!/usr/bin/env python
"""VAR0071 modified extractor (private copy of scripts/extract_pileup_features.py).

Modifications vs the shared script:
  1. Ref-read NM baseline (NM distribution on REF reads) so the alt reads' NM
     can be judged against the local background.
  2. Per-alt-read mismatch detail: every other position on each alt read where
     the read base differs from the pooled (tumor+normal) primary-read consensus
     at that position, reporting refpos, ref>alt, base quality, and distance from
     the candidate. This tests whether the extra mismatches (NM med 2) are a
     consistent shared signature (artifact/misalignment) or scattered noise.
     Pooled-consensus ref bases are restricted to BQ>=25 primary reads.
  3. Neighbor-support window +/-15 bp: positions where >=2 primary reads carry a
     non-consensus allele (neighboring variant / systematic context).
Output identical in spirit to the original; no verdict computed here.
"""
import argparse, json, sys, statistics as st
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

FLANK = 15
CONSENSUS_MIN_BQ = 25


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def pileup_rows(bam, chrom, start0, end0):
    """yield (refpos0, qpos, aln) for primary reads, min_base_quality=0."""
    for col in bam.pileup(chrom, max(0, start0), end0, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            yield col.reference_pos, pr.query_position, aln


def build_consensus(bams, chrom, pos0, flank):
    lo, hi = pos0 - flank, pos0 + flank
    counts = {}
    for bam in bams:
        for p, q, aln in pileup_rows(bam, chrom, lo, hi):
            if q is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            if aln.query_qualities[q] < CONSENSUS_MIN_BQ:
                continue
            counts.setdefault(p, {}).setdefault(aln.query_sequence[q].upper(), 0)
            counts[p][aln.query_sequence[q].upper()] += 1
    cons = {}
    for p in range(lo, hi):
        c = counts.get(p)
        if not c:
            continue
        best = max(c.items(), key=lambda kv: kv[1])
        if len(c) and best[1] >= 0.7 * sum(c.values()):
            cons[p] = best[0]
    return cons


def profile(bam, chrom, pos1, ref, alt, cons):
    pos0 = pos1 - 1
    reads = []
    for p, q, aln in pileup_rows(bam, chrom, pos0, pos0 + 1):
        if p != pos0 or q is None or aln.query_sequence is None:
            continue
        bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
        qlen = aln.query_length or len(aln.query_sequence)
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        reads.append(dict(base=aln.query_sequence[q].upper(), bq=bq,
                          mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                          end_dist=min(q, qlen - 1 - q), nm=nm, qpos=q, aln=aln,
                          ref_start=int(aln.reference_start)))
    ref_r = [r for r in reads if r["base"] == ref.upper()]
    alt_r = [r for r in reads if r["base"] == alt.upper()]
    oth_r = [r for r in reads if r["base"] not in (ref, alt)]
    n_ref, n_alt = len(ref_r), len(alt_r)

    feats = dict(primary_depth=len(reads), ref_count=n_ref, alt_count=n_alt,
                 other_base_count=len(oth_r),
                 vaf_from_reads=round(n_alt / max(1, n_ref + n_alt), 4))
    feats["ref_nm"] = _agg([r["nm"] for r in ref_r])
    feats["alt_nm"] = _agg([r["nm"] for r in alt_r])
    alt_fwd = sum(1 for r in alt_r if not r["is_rev"])
    ref_fwd = sum(1 for r in ref_r if not r["is_rev"])
    feats["alt_strand_fwd"], feats["alt_strand_rev"] = alt_fwd, n_alt - alt_fwd
    feats["ref_strand_fwd"], feats["ref_strand_rev"] = ref_fwd, n_ref - ref_fwd
    if n_alt and n_ref:
        _, p = fisher_exact([[alt_fwd, n_alt - alt_fwd], [ref_fwd, n_ref - ref_fwd]])
        feats["strand_bias_fisher_p"] = round(float(p), 5)
    feats["alt_mapq"] = _agg([r["mapq"] for r in alt_r])
    feats["alt_baseq"] = _agg([r["bq"] for r in alt_r])
    feats["alt_distinct_fragment_starts"] = len({r["ref_start"] for r in alt_r})
    feats["alt_proper_pair"] = sum(1 for r in alt_r if r["aln"].is_proper_pair)
    feats["alt_readpos_frac"] = dict(
        _agg=[round((r["qpos"]) / max(1, (r["aln"].query_length or 1)), 3) for r in alt_r])

    table = []
    for r in alt_r:
        a = r["aln"]
        seq, qual = a.query_sequence, a.query_qualities
        mm = []
        for col in a.get_aligned_pairs(matches_only=True):
            q, rp = col[0], col[1]
            if q is None or rp is None or q == r["qpos"]:
                continue
            cb = cons.get(rp)
            if cb is None:
                continue
            qb = seq[q].upper()
            if qb != cb:
                mm.append(dict(refpos=rp + 1, consensus=cb, read=qb,
                               bq=int(qual[q]) if qual is not None else None,
                               dist_from_var=rp - pos0))
        table.append(dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                          end_dist=r["end_dist"], nm=r["nm"],
                          other_mismatches=mm))
    feats["alt_read_table"] = table

    # neighbor window: positions with >=2 primary reads carrying a non-consensus allele
    neigh = {}
    for p, q, aln in pileup_rows(bam, chrom, pos0 - FLANK, pos0 + FLANK + 1):
        if p == pos0 or q is None or aln.query_sequence is None or aln.query_qualities is None:
            continue
        cb = cons.get(p)
        if cb is None:
            continue
        qb = aln.query_sequence[q].upper()
        if qb != cb and aln.query_qualities[q] >= CONSENSUS_MIN_BQ:
            neigh.setdefault(p + 1, {"consensus": cb, "n": 0, "fwd": 0})
            neigh[p + 1]["n"] += 1
            if not aln.is_reverse:
                neigh[p + 1]["fwd"] += 1
    feats["neighbor_nonconsensus"] = {str(p): d for p, d in neigh.items() if d["n"] >= 2}
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos0 = a.pos - 1
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    cons = build_consensus([bt, bn], a.chrom, pos0, FLANK)
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=a.ref.upper(), alt=a.alt.upper(), coord="1-based",
                  flank=FLANK, consensus_source="pooled primary BQ>=25",
                  samples=["tumor", "normal"])
    report["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt, cons)
    report["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt, cons)
    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = report[tag]
        print(f"{tag.upper()}: depth={s['primary_depth']} ref={s['ref_count']} alt={s['alt_count']} "
              f"vaf={s['vaf_from_reads']} strand={s['alt_strand_fwd']}/{s['alt_strand_rev']} SBp={s.get('strand_bias_fisher_p')} "
              f"NMalt={s['alt_nm']} NMref={s['ref_nm']} starts={s['alt_distinct_fragment_starts']} "
              f"end<=5:{s.get('alt_within_5bp_of_end','-')}")
        for row in s["alt_read_table"]:
            print("   altread", row["strand"], "BQ", row["bq"], "MQ", row["mapq"],
                  "end_d", row["end_dist"], "NM", row["nm"],
                  "otherMM", [(m["refpos"], f"{m['consensus']}>{m['read']}", "dv" + str(m["dist_from_var"]), "BQ" + str(m["bq"])) for m in row["other_mismatches"]])
        print("   neighbor nonconsensus:", json.dumps(s["neighbor_nonconsensus"]))


if __name__ == "__main__":
    main()