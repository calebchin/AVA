#!/usr/bin/env python
"""Custom derived-feature script for VAR0094 (my modified copy of extract_pileup_features.py).

Changes vs the shared script:
  * collects EVERY primary read at the locus (ref AND alt), not just alt features
  * computes the ref-read end-distance baseline (so alt-read end clustering can be
    judged against what ordinary reads look like at this site)
  * verifies the consensus ref base from the reads themselves
  * records the mate / fragment info and per-read window of all reads
  * emits a full per-read table (capped at 200) for both samples
No labels, no caller info, no annotations -- pure pileup evidence.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr3", 10018523, "T", "C"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0094/derived_features.json"


def sample_profile(bam, sample):
    pos0 = POS1 - 1
    reads = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(base=None, bq=None, mapq=int(aln.mapping_quality),
                     is_rev=bool(aln.is_reverse), qpos=None, end_dist=None, nm=None,
                     softclip=0, start=int(aln.reference_start), tlen=int(aln.tlen or 0),
                     frag_start=None, mate_start=None, flags=int(aln.flag),
                     is_dup=bool(aln.is_duplicate), is_sec=bool(aln.is_secondary),
                     is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                     del_or_skip=(qpos is None))
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    r["bq"] = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                r["qpos"] = int(qpos)
                r["end_dist"] = min(qpos, qlen - 1 - qpos)
                r["read_len"] = qlen
                # fragment start = min of both pair ends' alignment starts when known
                try:
                    nxt = aln.next_reference_start
                    if nxt >= 0:
                        r["frag_start"] = min(r["start"], nxt)
                        r["mate_start"] = int(nxt)
                except Exception:
                    pass
            try:
                r["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            if aln.cigartuples:
                r["softclip"] = sum(l for op, l in aln.cigartuples if op == 4)
            reads.append(r)

    prim = [r for r in reads if not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"]) and not r["del_or_skip"]]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]

    def agg(vals):
        vals = [v for v in vals if v is not None]
        if not vals:
            return dict(n=0)
        return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                    median=round(float(st.median(vals)), 3), min=min(vals), max=max(vals))

    # ---- ref-read read-position baseline (all ref reads, both strands) ----
    ref_ed = [r["end_dist"] for r in ref_r]
    ref_fwd_ed = [r["end_dist"] for r in ref_r if not r["is_rev"]]
    ref_rev_ed = [r["end_dist"] for r in ref_r if r["is_rev"]]
    n = len(prim)
    # empirical probability a read at this site has end_dist <= k
    frac_le = {k: round(sum(1 for d in ref_ed if d <= k) / len(ref_ed), 4) if ref_ed else None
               for k in (5, 7, 10, 20, 30)}
    frac_le_rev = {k: round(sum(1 for d in ref_rev_ed if d <= k) / len(ref_rev_ed), 4) if ref_rev_ed else None
                   for k in (5, 7, 10, 20, 30)}
    # alt reads observed all end_dist <=7 and all reverse:
    # P(3 specific draws each <=7) under ref end-dist distribution:
    p_ed = frac_le.get(7)
    p_all_3_ed = round(p_ed ** 3, 5) if p_ed is not None else None
    p_rev = (len(ref_rev_ed) / len(ref_r)) if ref_r and len(ref_r) else None
    p_all3_rev = round(p_rev ** 3, 5) if p_rev is not None else None
    n_rev_alt_tumor_side = None
    # joint empirical: fraction of REV ref reads with end_dist <=7 (the alt pattern)
    frac_rev_le7 = None
    if ref_rev_ed:
        frac_rev_le7 = round(sum(1 for d in ref_rev_ed if d <= 7) / len(ref_rev_ed), 4)

    # consensus base check
    bases = Counter(r["base"] for r in prim)

    # context: pileup across a +/-5bp window to look for a cluster of errors
    window = []
    w0, w1 = pos0 - 5, pos0 + 6
    for col in bam.pileup(CHROM, w0, w1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if w0 <= col.reference_pos < w1:
            counts = Counter()
            bqs = []
            for pr in col.pileups:
                aln = pr.alignment
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                b = aln.query_sequence[qp].upper()
                counts[b] += 1
                if aln.query_qualities is not None:
                    bqs.append(int(aln.query_qualities[qp]))
            window.append(dict(off_1based=col.reference_pos - pos0,
                               consensus=counts.most_common(1)[0][0] if counts else None,
                               counts=dict(counts), mean_bq=round(st.mean(bqs), 1) if bqs else None))

    feats = dict(
        sample=sample, n_primary=n,
        consensus_base=bases.most_common(1)[0][0], base_counts=dict(bases),
        all_reads_same_base=(len(bases) == 1),
        ref_end_dist_all=agg(ref_ed), ref_end_dist_fwd=agg(ref_fwd_ed),
        ref_end_dist_rev=agg(ref_rev_ed),
        ref_frac_end_dist_le=frac_le, ref_rev_frac_end_dist_le=frac_le_rev,
        ref_rev_frac_le7=frac_rev_le7,
        alt_end_dist=agg([r["end_dist"] for r in alt_r]),
        p_all_alt_ed_le7_given_ref=p_all_3_ed,
        p_all_alt_rev_given_ref=p_all3_rev,
        ref_mapq=agg([r["mapq"] for r in ref_r]),
        alt_mapq=agg([r["mapq"] for r in alt_r]),
        window_context=window,
        alt_frag_starts=sorted({r["frag_start"] for r in alt_r if r["frag_start"] is not None}),
        alt_starts=sorted({r["start"] for r in alt_r}),
        ref_frac_same_start_cluster=None,
    )
    return feats, dict(ref=[r for r in ref_r], alt=[r for r in alt_r])


bt = bam_access.open_tumor()
ft, tabs_t = sample_profile(bt, "tumor")
bt.close()
bn = bam_access.open_normal()
fn, tabs_n = sample_profile(bn, "normal")
bn.close()

report = dict(variant_id="VAR0094", locus=f"{CHROM}:{POS1}", change=f"{REF}>{ALT}",
              derived_features=dict(
                  tumor=ft,
                  normal={k: v for k, v in fn.items() if k != "ref_rev_frac_le7" or True},
              ),
              per_read_ref_table=dict(
                  tumor=[dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                              end_dist=r["end_dist"], qpos=r["qpos"], nm=r["nm"],
                              frag_start=r["frag_start"], read_len=r.get("read_len"))
                         for r in tabs_t["ref"]],
                  normal=[dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                               end_dist=r["end_dist"], qpos=r["qpos"], nm=r["nm"],
                               frag_start=r["frag_start"], read_len=r.get("read_len"))
                          for r in tabs_n["ref"]],
              ))
with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

print(json.dumps(dict(tumor=ft, normal=fn), indent=2))