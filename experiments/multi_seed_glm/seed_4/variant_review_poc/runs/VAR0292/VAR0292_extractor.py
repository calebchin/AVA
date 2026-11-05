#!/usr/bin/env python
"""Modified copy of scripts/extract_pileup_features.py for VAR0292 (chr14:105771432 T>C).

Changes vs the shared script (permitted extractor copy):
  * REF-read counterpart stats: ref read-end-distance dist, ref near-end fractions,
    ref NM dist, ref MAPQ dist (comparable baselines, not alt-only numbers).
  * Local-context mismatch profiling over a +/-20bp window via a single bam.fetch:
    per-read mismatches vs a BQ>=30 majority consensus; alt vs ref read summaries,
    to test misalignment/mis-mapping (neighboring mismatch clusters on alt reads).
  * Alt-read geometry: 5'-prime query position of the alt base, query length,
    whether the alt base is in the terminal 10 bases.
No labels, callers, VAFs, annotations or network resources are used.
"""
import argparse, json, statistics as st, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

WIN = 20


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def window_view(bam, chrom, pos1, ref, alt):
    p0 = pos1 - 1
    lo, hi = p0 - WIN, p0 + WIN + 1
    per_read = {}   # name -> dict(refpos -> (base, bq))
    for read in bam.fetch(chrom, lo, hi):
        if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
            continue
        if read.query_sequence is None:
            continue
        d = {}
        try:
            aligned = [(qp, rp) for qp, rp in read.get_aligned_pairs(matches_only=True)
                       if rp is not None and lo <= rp < hi]
        except Exception:
            continue
        for qp, rp in aligned:
            d[rp] = (read.query_sequence[qp].upper(), read.query_qualities[qp] if read.query_qualities else None)
        if d:
            key = (read.query_name, read.reference_start, read.is_reverse)
            per_read[key] = d
    # consensus per position (BQ>=30 primary overlap reads)
    consensus, ctx_depth = {}, {}
    for rp in range(lo, hi):
        cnt = {}
        for d in per_read.values():
            if rp in d:
                b, q = d[rp]
                if q is not None and q >= 30:
                    cnt[b] = cnt.get(b, 0) + 1
        if cnt:
            consensus[rp] = max(cnt, key=cnt.get)
            ctx_depth[rp] = sum(cnt.values())
    # per-read local mismatch counts for reads carrying the locus
    out = {}
    for key, d in per_read.items():
        if p0 not in d:
            continue
        mism = 0
        for rp in d:
            if rp not in consensus:
                continue
            b, q = d[rp]
            if q is not None and q >= 20 and b != consensus[rp]:
                mism += 1
        out[key] = dict(base=d[p0][0], bq=d[p0][1], local_mism_q20=mism)
    return dict(consensus="".join(consensus.get(rp, "?") for rp in range(lo, hi)),
                ctx_depth=ctx_depth, per_read=out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    ref = a.ref.upper(); alt = a.alt.upper()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=ref, alt=alt, genome="GRCh38", coord="1-based")
    for tag, opener in (("tumor", bam_access.open_tumor),
                        ("normal", bam_access.open_normal)):
        bam = opener()
        # base calls at the locus via single-column pileup (as shared script)
        prim = []
        for col in bam.pileup(a.chrom, a.pos - 1, a.pos, truncate=True,
                              stepper="nofilter", max_depth=1_000_000,
                              min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != a.pos - 1:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                qlen = aln.query_length or len(aln.query_sequence)
                ed = min(qpos, qlen - 1 - qpos)
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                prim.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                                 is_rev=bool(aln.is_reverse), end_dist=ed, qpos=qpos,
                                 qlen=qlen, nm=nm, start=int(aln.reference_start)))
        ref_r = [r for r in prim if r["base"] == ref]
        alt_r = [r for r in prim if r["base"] == alt]
        oth = [r for r in prim if r["base"] not in (ref, alt)]
        nmh = {}
        for r in ref_r:
            if r["nm"] is not None:
                nmh[r["nm"]] = nmh.get(r["nm"], 0) + 1
        feats = dict(
            depth=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth),
            ref_mapq_dist=sorted(r["mapq"] for r in ref_r),
            ref_mapq_lt20=sum(1 for r in ref_r if r["mapq"] < 20),
            ref_nm_histogram=nmh,
            ref_end_dist=_agg([r["end_dist"] for r in ref_r]),
            ref_within_5bp=sum(1 for r in ref_r if r["end_dist"] <= 5),
            ref_within_30bp=sum(1 for r in ref_r if r["end_dist"] <= 30),
            ref_within_60bp=sum(1 for r in ref_r if r["end_dist"] <= 60),
            alt_mapq_dist=sorted(r["mapq"] for r in alt_r),
            alt_end_dist=sorted(r["end_dist"] for r in alt_r),
            alt_5prime_qpos=sorted(r["qpos"] for r in alt_r),
            alt_qlen=sorted(r["qlen"] for r in alt_r),
            alt_start=sorted(r["start"] for r in alt_r),
            alt_nm=sorted((r["nm"] for r in alt_r if r["nm"] is not None)),
            ref_distinct_starts=len({r["start"] for r in ref_r}),
            ref_start_min=min((r["start"] for r in ref_r), default=None),
            ref_start_max=max((r["start"] for r in ref_r), default=None),
        )
        wv = window_view(bam, a.chrom, a.pos, ref, alt)
        alt_local = [v["local_mism_q20"] for k, v in wv["per_read"].items() if v["base"] == alt]
        ref_local = [v["local_mism_q20"] for k, v in wv["per_read"].items() if v["base"] == ref]
        feats["context_window"] = f"[{a.pos - WIN}, {a.pos + WIN}]"
        feats["context_consensus"] = wv["consensus"]
        feats["context_depth"] = wv["ctx_depth"]
        feats["alt_local_mism"] = sorted(alt_local)
        feats["ref_local_mism"] = sorted(ref_local)
        feats["n_reads_with_locus_in_window"] = len(wv["per_read"])
        report[tag + "_extra"] = feats
        bam.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report["tumor_extra"], indent=2))
    print(json.dumps(report["normal_extra"], indent=2))


if __name__ == "__main__":
    main()