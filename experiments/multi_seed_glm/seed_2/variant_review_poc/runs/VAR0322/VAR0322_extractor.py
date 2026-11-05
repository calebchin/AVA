#!/usr/bin/env python
"""VAR0322 custom view: extra context beyond the shared extractor.

Changes vs the shared script (extract_pileup_features.py):
  1. Report NM distribution of REF reads (background mismatch burden) so alt-read
     NM can be judged relative to the local background, not in isolation.
  2. Detailed profile of the single 'other base' read in tumor.
  3. Span and clustering of alt fragment starts (start-to-start distances).
  4. Mate-name check: whether alt reads are mates of the same fragment instead
     of independent molecules (no duplicated read names).
  5. Alt reads' aligned length, qpos fraction, distance to both ends.
  6. Pileup +/-5bp context: alt-base counts in the flanking window in both
     samples (neighboring variant / low-complexity context).
No verdict is emitted; features only. Reads via bam_access helper only.
"""
import json, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr7", 150918417, "A", "T"
POS0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0322/custom_features.json"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def sample_profile(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(base=None, bq=None, qpos=None, qlen=None, nm=None,
                       mq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                       ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                       name=aln.query_name, is_dup=bool(aln.is_duplicate),
                       sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
                       mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None))
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    rec["bq"] = int(aln.query_qualities[qpos])
                rec["qpos"] = qpos
                rec["qlen"] = aln.query_length or len(aln.query_sequence)
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            reads.append(rec)
    return reads


def window_alt_counts(bam):
    counts = {}
    for p in range(POS0 - 5, POS0 + 6):
        c = Counter()
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                c[aln.query_sequence[pr.query_position].upper()] += 1
        counts[p + 1] = dict(c)
    return counts


report = dict(variant_id="VAR0322", locus=f"{CHROM}:{POS}", ref=REF, alt=ALT,
              note="Custom context features; no verdict.")

for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    reads = sample_profile(bam)
    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["is_dup"]) and r["base"]]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    oth_r = [r for r in prim if r["base"] not in (REF, ALT)]

    s = dict(NM_ref=agg([r["nm"] for r in ref_r]), NM_alt=agg([r["nm"] for r in alt_r]),
             BQ_ref=agg([r["bq"] for r in ref_r]), BQ_alt=agg([r["bq"] for r in alt_r]),
             alt_readlen=agg([r["qlen"] for r in alt_r]))
    starts = sorted(r["ref_start"] for r in alt_r)
    s["alt_starts"] = starts
    s["alt_start_span_bp"] = (starts[-1] - starts[0]) if starts else None
    s["alt_names"] = [r["name"] for r in alt_r]
    name_counts = Counter(r["name"] for r in alt_r)
    s["alt_name_dup_pairs"] = {n: c for n, c in name_counts.items() if c > 1}
    s["alt_qpos_frac"] = [round(r["qpos"] / max(r["qlen"] - 1, 1), 3) for r in alt_r]
    s["alt_strands"] = ["-" if r["rev"] else "+" for r in alt_r]
    s["alt_mate_starts"] = [r["mate_start"] for r in alt_r]
    s["ref_fwd"] = sum(1 for r in ref_r if not r["rev"])
    s["ref_rev"] = sum(1 for r in ref_r if r["rev"])
    s["NM_ref_hist"] = dict(Counter(r["nm"] for r in ref_r))
    s["NM_alt_hist"] = dict(Counter(r["nm"] for r in alt_r))
    s["other_read_detail"] = [dict(base=r["base"], bq=r["bq"], mq=r["mq"], nm=r["nm"],
                                   qpos=r["qpos"], qlen=r["qlen"], rev=r["rev"],
                                   ref_start=r["ref_start"]) for r in oth_r[:5]]
    s["alt_left_end_dist"] = sorted(r["qpos"] for r in alt_r)
    s["alt_right_end_dist"] = sorted(r["qlen"] - 1 - r["qpos"] for r in alt_r)
    report[sample] = s
    wc = window_alt_counts(bam)
    report[sample]["ALTcount_pm5_window"] = wc
    bam.close()

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

for sample in ("tumor", "normal"):
    s = report[sample]
    print(f"== {sample} ==")
    print(" NM_ref:", s["NM_ref"], "hist:", s["NM_ref_hist"])
    print(" NM_alt:", s["NM_alt"], "hist:", s["NM_alt_hist"])
    print(" BQ_ref:", s["BQ_ref"])
    print(" BQ_alt:", s["BQ_alt"])
    print(" alt_readlen:", s["alt_readlen"], "alt_strands:", s["alt_strands"])
    print(" alt_starts:", s["alt_starts"], "span:", s["alt_start_span_bp"])
    print(" alt_mate_starts:", s["alt_mate_starts"])
    print(" alt_names:", s["alt_names"], "pair-dup:", s["alt_name_dup_pairs"])
    print(" alt_qpos_frac:", s["alt_qpos_frac"])
    print(" alt_left_end_dist:", s["alt_left_end_dist"], "alt_right_end_dist:", s["alt_right_end_dist"])
    print(" other_read_detail:", s["other_read_detail"])
    print(" ALT window counts:", s["ALTcount_pm5_window"])
print("wrote", OUT)