#!/usr/bin/env python
"""Supplemental context features for VAR0032 (own workspace copy; uses bam_access only)."""
import collections, json, statistics as st
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 14031338 - 1
CHROM = "chr16"
REF, ALT = "G", "A"

def profile(bam, label):
    pos0 = POS0
    alt_reads, all_reads = [], []
    qlens = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            seq = aln.query_sequence
            qlen = aln.query_length or (len(seq) if seq else None)
            base = seq[qpos].upper() if (qpos is not None and seq) else None
            bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None
            rec = dict(base=base, qpos=qpos, qlen=qlen, bq=bq,
                       mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                       start=int(aln.reference_start),
                       dup=aln.is_duplicate, sec=aln.is_secondary or aln.is_supplementary,
                       qc=aln.is_qcfail, mate_rev=aln.mate_is_reverse,
                       ins=None, tlen=int(aln.template_length),
                       cigar=aln.cigartuples, nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None))
            all_reads.append(rec)
            if base == ALT and not (aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail):
                alt_reads.append(rec)
    # in-read position of the alt base
    frac, left, right = [], [], []
    for r in alt_reads:
        if r["qpos"] is not None and r["qlen"]:
            l = r["qpos"]; rr = r["qlen"] - 1 - r["qpos"]
            left.append(l); right.append(rr); frac.append(round(r["qpos"] / r["qlen"], 3))
    out = dict(sample=label, n_primary_alt=len(alt_reads),
               read_len=_agg([r["qlen"] for r in alt_reads]),
               alt_qpos_from_left=_agg(left), alt_qpos_from_right=_agg(right),
               alt_qpos_frac=_agg(frac),
               read_lengths_counter=dict(collections.Counter(r["qlen"] for r in alt_reads if r["qlen"])),
               tlen_abs_agg=_agg([abs(r["tlen"]) for r in alt_reads if r["tlen"]],
                                 ) if any(r["tlen"] for r in alt_reads) else None,
               mate_strand_agree=sum(1 for r in alt_reads if r["mate_rev"] == r["rev"]),
               nm_dist=dict(collections.Counter(r["nm"] for r in alt_reads if r["nm"] is not None)),
               first12_starts=sorted(r["start"] for r in alt_reads)[:12],
               start_span=(min(r["start"] for r in alt_reads), max(r["start"] for r in alt_reads)) if alt_reads else None,
               insertions_near=None,
               indel_within_20=None)
    # nearby indel / other-base context in a +/-30bp window: count mismatches vs majority per column,
    # and indel CIGAR ops overlapping the window
    lo, hi = pos0 - 30, pos0 + 30
    col_counts = {}
    indels = collections.Counter()
    for col in bam.pileup(CHROM, lo, hi + 1, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        bases = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            bases[b] += 1
        if bases:
            col_counts[p] = bases
    # other-BQ alt reads at this site
    lowbq_alt = [r for r in all_reads if r["base"] == ALT and r["bq"] is not None and r["bq"] < 20]
    out["alt_reads_lowbq_all"] = [dict(bq=r["bq"], mapq=r["mapq"]) for r in lowbq_alt]
    return out, col_counts

def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3), median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))

def main():
    report = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        info, cols = profile(bam, name)
        # window mismatch context: for each column in window, non-consensus count
        ctx = []
        for p in sorted(cols):
            c = cols[p]
            tot = sum(c.values())
            top, n_top = c.most_common(1)[0]
            if tot >= 5 and n_top < tot:
                ctx.append(dict(pos=p + 1, total=tot, top=top, n_top=n_top,
                                others={k: v for k, v in c.items() if k != top}))
        info["window_nonconsensus_columns"] = ctx
        report[name] = info
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0032/context.json", "w") as fh:
        json.dump(report, fh, indent=2)
    for k, v in report.items():
        print(f"== {k} ==")
        for key, val in v.items():
            if key == "window_nonconsensus_columns":
                print(" window_nonconsensus_columns:", len(val), "entries")
                for e in val:
                    print("   ", e)
            else:
                print(f" {key}: {val}")

main()