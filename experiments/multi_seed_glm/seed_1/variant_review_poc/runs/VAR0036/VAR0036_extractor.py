#!/usr/bin/env python
"""VAR0036 modified extractor: additional read-level features beyond shared script.

Changes vs shared extract_pileup_features.py (all additive):
 1. ref_read_table: per-read detail for REF reads (NM/BQ/MQ baseline comparison).
 2. ref_nm distribution aggregated in-sample as a baseline vs alt NM.
 3. Per-read mismatch profile vs per-column consensus in +/-50bp around the locus:
    counts mismatches per read and whether ALT reads share mismatch positions with
    each other (systematic-misalignment signature).
 4. Mate support: for each alt read, find other reads with same read-prefix qname
    covering the locus and their base there (overlapping-fragment concordance).
 5. Full base spectrum at the site and 101bp consensus string for local context.
pysam constraint honored: pileup columns consumed inside the loop; separate handles
for the site pass vs the window sweep.
"""
import argparse, json, statistics as st, collections
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

HALFWIN = 60


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile(bam_open, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    # pass 1: site reads
    rows = []
    bam = bam_open()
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
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            rows.append(dict(qname=aln.query_name, base=base, bq=bq,
                             mapq=int(aln.mapping_quality), is_rev=aln.is_reverse,
                             end_dist=end_dist,
                             nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                             softclip=softclip_len(aln), is_dup=aln.is_duplicate,
                             ref_start=int(aln.reference_start)))
    bam.close()

    # pass 2: window read spans (fresh handle)
    readspans = {}
    bam = bam_open()
    for aln in bam.fetch(chrom, max(0, pos0 - HALFWIN), pos0 + HALFWIN):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        m = {}
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            m[rp] = aln.query_sequence[qp].upper()
        readspans[aln.query_name] = dict(is_rev=aln.is_reverse, m=m)
    bam.close()

    colbases = collections.defaultdict(collections.Counter)
    for qs in readspans.values():
        for rp, b in qs["m"].items():
            colbases[rp][b] += 1
    cons = {rp: c.most_common(1)[0][0] for rp, c in colbases.items()}

    prim = [r for r in rows if r["base"] in (ref, alt) and not r["is_dup"]]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]

    mismatch_info = {}
    for r in prim:
        qs = readspans.get(r["qname"])
        if not qs:
            continue
        mismatch_info[r["qname"]] = [rp - pos0 for rp, b in qs["m"].items()
                                     if abs(rp - pos0) <= 50 and b != cons.get(rp)]

    alt_mm = {r["qname"]: mismatch_info.get(r["qname"], []) for r in alt_r}
    shared = collections.Counter()
    for mps in alt_mm.values():
        for d in mps:
            shared[d] += 1
    shared_multi = {str(d): c for d, c in shared.items() if c >= 2}

    qname_to_base = {r["qname"]: r["base"] for r in prim}
    mate_report = []
    seen = set()
    for r in alt_r:
        qn = r["qname"]
        if qn in seen:
            continue
        seen.add(qn)
        prefix = qn.split("/")[0].split(".")[0]
        mates = [qname_to_base[q] for q, b in qname_to_base.items()
                 if q != qn and q.split("/")[0].split(".")[0] == prefix]
        mate_report.append(dict(qname=qn, base=r["base"], mate_bases=mates))

    ref_nm_vals = [r["nm"] for r in ref_r if r["nm"] is not None]
    return dict(
        primary_n=len(prim), ref_n=len(ref_r), alt_n=len(alt_r),
        site_spectrum={k: v for k, v in collections.Counter(r["base"] for r in prim).items()},
        alt_read_table=[dict(qname=r["qname"], strand=("-" if r["is_rev"] else "+"),
                             bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"],
                             nm=r["nm"], ref_start=r["ref_start"]) for r in alt_r],
        ref_nm_agg=dict(n=len(ref_nm_vals),
                        mean=round(st.mean(ref_nm_vals), 2) if ref_nm_vals else None,
                        median=st.median(ref_nm_vals) if ref_nm_vals else None,
                        max=max(ref_nm_vals) if ref_nm_vals else None),
        alt_mm_positions=dict(alt_mm),
        alt_shared_mismatch_offsets=shared_multi,
        alt_mate_check=mate_report,
        consensus_at_site=cons.get(pos0),
        window_consensus="".join(cons.get(pos0 + d, "?") for d in range(-50, 51)),
    )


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
                  ref=a.ref.upper(), alt=a.alt.upper(),
                  tumor=profile(bam_access.open_tumor, a.chrom, a.pos, a.ref.upper(), a.alt.upper()),
                  normal=profile(bam_access.open_normal, a.chrom, a.pos, a.ref.upper(), a.alt.upper()))
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print("wrote", a.out)


if __name__ == "__main__":
    main()