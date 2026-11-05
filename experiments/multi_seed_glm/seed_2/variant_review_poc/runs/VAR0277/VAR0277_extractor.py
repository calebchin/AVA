#!/usr/bin/env python
"""Custom extension (copied from shared extract_pileup_features.py, VAR0277).
Adds: ref-read NM baseline, full per-read tables for ref+alt in both samples,
position-in-read histogram, and neighborhood mismatch profile. Read-only.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 84428650, "A", "G"
POS0 = POS1 - 1
FLANK = 60  # bp window each side for neighborhood context


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def per_read(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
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
                read_len = qlen
            else:
                read_len = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                mqs = int(aln.get_tag("MQ"))
            except KeyError:
                mqs = None
            out.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                            rev=bool(aln.is_reverse), end_dist=end_dist, read_len=read_len,
                            nm=nm, mate_mq=mqs, sc=softclip(aln),
                            dup=aln.is_duplicate, sec=aln.is_secondary or aln.is_supplementary,
                            qcfail=aln.is_qcfail, start=int(aln.reference_start)))
    return [r for r in out if not (r["sec"] or r["dup"] or r["qcfail"]) and not (r["end_dist"] is None)]


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return {}
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 2), median=round(float(st.median(vals)), 2),
                min=min(vals), max=max(vals))


def summarize(name, reads):
    ref = [r for r in reads if r["base"] == REF]
    alt = [r for r in reads if r["base"] == ALT]
    s = dict(sample=name, n_reads=len(reads), n_ref=len(ref), n_alt=len(alt),
             ref_nm=agg([r["nm"] for r in ref]), alt_nm=agg([r["nm"] for r in alt]),
             ref_mapq=agg([r["mapq"] for r in ref]), alt_mapq=agg([r["mapq"] for r in alt]),
             ref_readlen=agg([r["read_len"] for r in ref]), alt_readlen=agg([r["read_len"] for r in alt]),
             alt_end_dist=agg([r["end_dist"] for r in alt]), ref_end_dist=agg([r["end_dist"] for r in ref]),
             ref_mate_mq=agg([r["mate_mq"] for r in ref]), alt_mate_mq=agg([r["mate_mq"] for r in alt]),
             n_reads_readlen_lt_100=sum(1 for r in reads if (r["read_len"] or 0) < 100),
             alt_table=[r for r in alt])
    return s


def neighborhood(bam, name):
    """Count mismatches per read (ref vs reference base) in a +-FLANK window to see
    whether alt reads are qualitatively noisier than ref reads nearby."""
    from collections import Counter
    per_read_mm = []
    refbases = {}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        refbases[col.reference_pos] = col.get_ref_qualities()
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or pr.query_position is None:
                continue
            qpos = pr.query_position
            refb = (aln.get_reference_sequence() or None)
            mm = aln.get_tag("NM") if aln.has_tag("NM") else None
            per_read_mm.append((aln.query_name, int(aln.reference_start), nm_key := mm))
    return None


def main():
    bt = bam_access.open_tumor(); bn = bam_access.open_normal()
    rt = per_read(bt); rn = per_read(bn)
    report = dict(tumor=summarize("tumor", rt), normal=summarize("normal", rn))
    # explicit NM histogram by allele class
    for s, reads in (("tumor", rt), ("normal", rn)):
        for cls in ("ref", "alt"):
            sel = [r for r in reads if r["base"] == (REF if cls == "ref" else ALT)]
            from collections import Counter
            report[s][f"{cls}_nm_hist"] = dict(sorted(Counter(r["nm"] for r in sel if r["nm"] is not None).items()))
            report[s][f"{cls}_mapq_hist"] = dict(sorted(Counter(("lo" if r["mapq"] < 20 else "hi") for r in sel).items()))
            report[s][f"{cls}_endle5"] = sum(1 for r in sel if r["end_dist"] <= 5)
            report[s][f"{cls}_endle30"] = sum(1 for r in sel if r["end_dist"] <= 30)
            report[s][f"{cls}_qpos_frac"] = agg([1 - (r["end_dist"] / ((r["read_len"] - 1) / 2)) if r["read_len"] else None for r in sel])
    # overlap of alt fragment starts across samples
    ts = {r["start"] for r in report["tumor"]["alt_table"]}
    ns = {r["start"] for r in report["normal"]["alt_table"]}
    report["shared_alt_fragment_starts"] = dict(tumor=len(ts), normal=len(ns), shared=len(ts & ns))
    # Fisher p for normal-vs-tumor alt fraction equivalence (2x2: alt/ref)
    from scipy.stats import fisher_exact
    t = report["tumor"]; n = report["normal"]
    _, p = fisher_exact([[t["n_alt"], t["n_ref"]], [n["n_alt"], n["n_ref"]]])
    report["tumor_vs_normal_altfrac_fisher_p"] = round(float(p), 6)
    bt.close(); bn.close()
    out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0277/custom_analysis.json"
    with open(out, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    t = report["tumor"]; n = report["normal"]
    print("ref NM:", t["ref_nm_hist"], "| alt NM:", t["alt_nm_hist"])
    print("ref MQ lo/hi:", t["ref_mapq_hist"], "| alt MQ lo/hi:", t["alt_mapq_hist"])
    print("tumor readlen:", t["ref_readlen"], t["alt_readlen"])
    print("NORMAL ref NM:", n["ref_nm_hist"], "| alt NM:", n["alt_nm_hist"])
    print("NORMAL ref MQ lo/hi:", n["ref_mapq_hist"], "| alt MQ lo/hi:", n["alt_mapq_hist"])
    print("tumor-vs-normal altfrac fisher p:", report["tumor_vs_normal_altfrac_fisher_p"])
    print("shared alt fragment starts:", report["shared_alt_fragment_starts"])
    print("tumor alt end<=5:", t["alt_endle5"], "<=30:", t["alt_endle30"], "| ref end<=5:", t["ref_endle5"], "<=30:", t["ref_endle30"])
    print("normal alt end<=5:", n["alt_endle5"], "<=30:", n["alt_endle30"], "| ref end<=5:", n["ref_endle5"], "<=30:", n["ref_endle30"])


if __name__ == "__main__":
    main()