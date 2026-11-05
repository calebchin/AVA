#!/usr/bin/env python
"""VAR0125 modified extractor (private copy, in my own workdir).

Base: shared scripts/extract_pileup_features.py (unchanged logic).
Changes I added, all local to this copy:
  1. ref_read_table-style baseline: NM and BQ distribution of REF reads in
     tumor and normal, so alt NM values can be judged against background.
  2. Fragment-level resolution for alt reads: qname of each alt read so
     fragment count is computed from read names (detects opposite-strand
      read pairs sharing a ref_start that are actually one fragment).
  3. Local mismatch context: for each alt read, count mismatches vs the
     consensus ref base within +/-10 read bp of the variant site
     (dense local errors would suggest misalignment/oxidative-type noise).
  4. Per-base pileup +/-10bp around the site (tumor) for artifact context.
No labels, no callers, no external files -- only the two alignments via
bam_access, same as the shared script.
"""
import json, os, sys, statistics as st
from collections import Counter
import pysam
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr6", 155025114, "C", "T"
POS0 = POS1 - 1
FLANK = 10


def softclip(a):
    if a.cigartuples is None:
        return 0
    return sum(l for op, l in a.cigartuples if op == 4)


def collect(bam):
    """One pileup at the site: per-read dicts with qname + aligned read coords."""
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                rows.append(dict(base=None, skip=True, qname=a.query_name,
                                 ref_start=int(a.reference_start)))
                continue
            bq = None if a.query_qualities is None else int(a.query_qualities[qpos])
            qlen = a.query_length or len(a.query_sequence)
            rows.append(dict(
                base=a.query_sequence[qpos].upper(), bq=bq,
                mapq=int(a.mapping_quality), rev=bool(a.is_reverse),
                end_dist=min(qpos, qlen - 1 - qpos), qpos=qpos,
                qname=a.query_name, ref_start=int(a.reference_start)))
    return rows


def pileup_window(bam, half=FLANK):
    """Consensus ref base at each offset in [POS0-half, POS0+half] from the pileup."""
    out = {}
    for col in bam.pileup(CHROM, POS0 - half, POS0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (POS0 - half <= p <= POS0 + half):
            continue
        c = Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            c[a.query_sequence[pr.query_position].upper()] += 1
        if sum(c.values()) >= 5:
            out[p] = c.most_common(1)[0][0]
    return out


def summarize(bam, label):
    rows = [r for r in collect(bam) if not r.get("skip")]
    ref_r = [r for r in rows if r["base"] == REF]
    alt_r = [r for r in rows if r["base"] == ALT]
    oth_r = [r for r in rows if r["base"] not in (REF, ALT)]
    cons = pileup_window(bam)

    # NM tag for ref and alt reads
    def tag_map():
        d = {}
        for a in bam.fetch(CHROM, POS0 - 300, POS0 + 300):
            if a.is_secondary or a.is_supplementary:
                continue
            try:
                d[a.query_name] = int(a.get_tag("NM"))
            except KeyError:
                pass
        return d
    nmtag = tag_map()

    # local mismatch context for ALT reads: compare their bases to the pileup
    # consensus (ref) within +/- FLANK bp of the variant site
    alt_local = []
    for a in bam.fetch(CHROM, POS0 - 300, POS0 + 300):
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        pair = a.get_aligned_pairs(matches_only=True)
        b2q = {rp: qp for qp, rp in pair}
        if POS0 not in b2q:
            continue
        if a.query_sequence[b2q[POS0]].upper() != ALT:
            continue
        qual = a.query_qualities
        mm = 0; checked = 0
        for rp, cons_base in cons.items():
            qp = b2q.get(rp)
            if qp is None:
                continue
            if qual is not None and qual[qp] < 25:
                continue
            checked += 1
            if a.query_sequence[qp].upper() != cons_base:
                mm += 1
        alt_local.append(dict(qname=a.query_name, local_mm_flank10=mm, checked=checked,
                              strand=("-" if a.is_reverse else "+"),
                              ref_start=int(a.reference_start), mate_start=None,
                              is_dup=bool(a.is_duplicate),
                              proper=bool(a.is_proper_pair), nm=nmtag.get(a.query_name)))

    # fragment resolution by qname
    qnames = [r["qname"] for r in alt_r]
    frags = sorted(set(qnames))
    start_table = {}
    for r in alt_r:
        start_table.setdefault(r["ref_start"], []).append(r["qname"])

    ref_bq_dist = Counter(r["bq"] for r in ref_r)
    ref_nm = [nmtag.get(r["qname"]) for r in ref_r]
    ref_nm = [v for v in ref_nm if v is not None]

    def d(vals):
        if not vals:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                    median=round(float(st.median(vals)), 3),
                    min=float(min(vals)), max=float(max(vals)))

    # alt read strand counts and fragment starts
    fwd = sum(1 for r in alt_r if not r["rev"]); rev = len(alt_r) - fwd
    ref_fwd = sum(1 for r in ref_r if not r["rev"]); ref_rev = len(ref_r) - ref_fwd
    p_sb = None
    if alt_r and ref_r:
        _, p_sb = fisher_exact([[fwd, rev], [ref_fwd, ref_rev]])
        p_sb = round(float(p_sb), 5)
    return dict(
        sample=label,
        depth=len(ref_r) + len(alt_r) + len(oth_r),
        ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
        alt_strand=f"{fwd}f/{rev}r", ref_strand=f"{ref_fwd}f/{ref_rev}r",
        fisher_p=p_sb,
        alt_bq=d([r["bq"] for r in alt_r]),
        ref_bq=d([r["bq"] for r in ref_r]),
        alt_qnames=qnames,
        alt_distinct_qnames=len(frags),
        alt_distinct_ref_starts=len(set(r["ref_start"] for r in alt_r)),
        alt_reads_sharing_start={str(k): v for k, v in start_table.items()},
        alt_end_dist=d([r["end_dist"] for r in alt_r]),
        alt_mapq=d([r["mapq"] for r in alt_r]),
        ref_mapq=d([r["mapq"] for r in ref_r]),
        ref_nm_dist=d(ref_nm),
        ref_nm_baseline=d(ref_nm),
        ref_bq_hist={str(k): v for k, v in sorted(ref_bq_dist.items())},
        consensus_ref_context={str(pos0 + 1): b for pos0, b in sorted(cons.items())},
        alt_local_mismatch=alt_local,
    )


def main():
    bt = bam_access.open_tumor()
    tn = summarize(bt, "tumor")
    bt.close()
    bn = bam_access.open_normal()
    nn = summarize(bn, "normal")
    bn.close()
    out = dict(variant_id="VAR0125", locus=f"{CHROM}:{POS1}", modified_extractor=True,
               tumor=tn, normal=nn)
    path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0125/evidence_extra.json"
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(dict(
        tumor=dict(alt_qnames=tn["alt_qnames"], distinct_qnames=tn["alt_distinct_qnames"],
                   ref_nm_baseline=tn["ref_nm_baseline"],
                   alt_local_mismatch=tn["alt_local_mismatch"],
                   context=tn["consensus_ref_context"]),
        normal=dict(ref_nm_baseline=nn["ref_nm_baseline"]),
    ), indent=2))
    print("# extra features -> " + path)


if __name__ == "__main__":
    main()