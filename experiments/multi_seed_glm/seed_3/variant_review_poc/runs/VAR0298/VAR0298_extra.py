#!/usr/bin/env python
"""Extra read-level views for VAR0298 chr15:29529272 T>G, using the same data path as
my modified copy of the shared extractor (bam_access). Adds: ref-read NM and
end-of-read mismatch baseline, mismatch placement within reads (edge vs middle),
and local flanking pileup error context. Evidence only -- no verdict."""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 29529272, "T", "G"
POS0 = POS1 - 1
W = 80            # window half-width for context
EDGE = 15         # terminal bp defined as "read edge"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def main():
    report = dict(locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
                  window_halfwidth_bp=W, edge_bp=EDGE)
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()

        # ---- single-column pass: per-read record at the locus ----
        alns = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if pr.query_position is None or a.query_sequence is None:
                    continue
                qpos = pr.query_position
                qlen = a.query_length or len(a.query_sequence)
                try:
                    nm = int(a.get_tag("NM"))
                except KeyError:
                    nm = None
                alns.append(dict(
                    base=a.query_sequence[qpos].upper(),
                    bq=int(a.query_qualities[qpos]) if a.query_qualities is not None else None,
                    nm=nm, mapq=int(a.mapping_quality), is_rev=a.is_reverse,
                    qpos=qpos, qlen=qlen, name=a.query_name,
                    end_dist=min(qpos, qlen - 1 - qpos), ref_start=int(a.reference_start),
                    mate_start=a.next_reference_start))
        ref_r = [r for r in alns if r["base"] == REF]
        alt_r = [r for r in alns if r["base"] == ALT]
        other_r = [r for r in alns if r["base"] not in (REF, ALT)]
        cover_names = {r["name"] for r in alns}

        # ---- window pass, processed eagerly ----
        per_read_edge_mms = {}          # name -> list of (offset, base, bq, dist_end)
        flank = []                      # (offset, cons, depth, noncons, others)
        for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False,
                              stepper="nofilter", max_depth=1_000_000,
                              min_base_quality=0, ignore_overlaps=False):
            rp = col.reference_pos
            if rp is None:
                continue
            nb, ntot = {}, 0
            for pr in col.pileups:
                a = pr.alignment
                if pr.query_position is None or a.query_sequence is None:
                    continue
                qpos = pr.query_position
                qlen = a.query_length or len(a.query_sequence)
                base = a.query_sequence[qpos].upper()
                bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
                dist_end = min(qpos, qlen - 1 - qpos)
                if a.query_name in cover_names and dist_end <= EDGE and bq is not None and bq <= 25:
                    if rp != POS0:
                        per_read_edge_mms.setdefault(a.query_name, []).append(
                            (rp - POS0, base, bq, dist_end))
                if not (a.is_secondary or a.is_supplementary or a.is_duplicate):
                    ntot += 1
                    nb[base] = nb.get(base, 0) + 1
            if rp == POS0 or not nb or ntot < 15 or len(nb) < 2:
                continue
            cons, cn = max(nb.items(), key=lambda kv: kv[1])
            if ntot - cn >= 3:
                flank.append(dict(offset=rp - POS0, cons=cons, depth=ntot,
                                  noncons=ntot - cn,
                                  others={k: v for k, v in nb.items() if k != cons}))

        n_cov = len(cover_names)
        s = dict(
            n_reads_at_locus=len(alns), n_ref=len(ref_r), n_alt=len(alt_r), n_other=len(other_r),
            ref_NM=agg([r["nm"] for r in ref_r]),
            ref_NM_within_edge=agg([r["nm"] for r in ref_r if r["end_dist"] <= EDGE]),
            ref_NM_beyond_edge=agg([r["nm"] for r in ref_r if r["end_dist"] > EDGE]),
            ref_bq_within_edge=agg([r["bq"] for r in ref_r if r["end_dist"] <= EDGE]),
            ref_bq_beyond_edge=agg([r["bq"] for r in ref_r if r["end_dist"] > EDGE]),
            ref_end_dist=agg([r["end_dist"] for r in ref_r]),
            ref_frac_within30end=round(sum(1 for r in ref_r if r["end_dist"] <= 30) / max(1, len(ref_r)), 3),
            ref_frac_within5end=round(sum(1 for r in ref_r if r["end_dist"] <= 5) / max(1, len(ref_r)), 3),
            alt_detail=[dict(name=r["name"], bq=r["bq"], nm=r["nm"], mapq=r["mapq"],
                             end_dist=r["end_dist"], is_rev=r["is_rev"], qpos=r["qpos"],
                             qlen=r["qlen"], ref_start=r["ref_start"], mate_start=r["mate_start"])
                        for r in alt_r],
            other_reads=[dict(base=r["base"], bq=r["bq"], nm=r["nm"], mapq=r["mapq"],
                              end_dist=r["end_dist"], is_rev=r["is_rev"]) for r in other_r[:20]],
            window_baseline=dict(
                n_reads_locus=n_cov,
                n_reads_with_lowBQ_edge_mismatch=len(per_read_edge_mms),
                frac_reads_with_lowBQ_edge_mismatch=round(len(per_read_edge_mms) / max(1, n_cov), 4),
                total_lowBQ_edge_mm_events=sum(len(v) for v in per_read_edge_mms.values()),
                median_bq_lowBQ_edge_mm=float(st.median(
                    [t[2] for v in per_read_edge_mms.values() for t in v])) if per_read_edge_mms else None),
            flank_noncons_ge3=flank,
        )
        report[tag] = s
        bam.close()

    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    for tag in ("tumor", "normal"):
        r = report[tag]
        print(f"== {tag}")
        print(f"   loc reads ref/alt/other={r['n_ref']}/{r['n_alt']}/{r['n_other']}")
        print(f"   refNM all={r['ref_NM']}  |<=15end={r['ref_NM_within_edge']}  |>15end={r['ref_NM_beyond_edge']}")
        print(f"   refBQ <=15end={r['ref_bq_within_edge']}  >15end={r['ref_bq_beyond_edge']}")
        print(f"   refEndDist={r['ref_end_dist']} fracRef<=30end={r['ref_frac_within30end']} fracRef<=5end={r['ref_frac_within5end']}")
        print(f"   edge-mm baseline: {r['window_baseline']}")
        for d in r["alt_detail"]:
            print(f"   ALT read {d}")
        for d in r["other_reads"]:
            print(f"   OTHER read {d}")
        print(f"   flank cols >=3 non-consensus: {len(r['flank_noncons_ge3'])}")
        for f in r["flank_noncons_ge3"][:20]:
            print(f"     {f}")
    print(f"(full record: {OUT})")


if __name__ == "__main__":
    main()