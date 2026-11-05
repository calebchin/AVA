#!/usr/bin/env python
"""Custom read-level investigation for VAR0050 chr16:7587588 A>T.

Uses bam_access.open_tumor()/open_normal() only (no labels, no web, no DBs).
Computes, per sample:
  1. Full detail of every alt-supporting read: mismatches vs local consensus
     (positions, bases, BQs), CIGAR, mate info, overlap with the other alt read.
  2. Identity + BQ of the 'other' base (neither ref nor alt) at the site.
  3. Local context window (+/-15 bp): per-position depth, consensus, count of
     each non-consensus base with BQs, to judge local noise.
  4. Ref-read BQ and NM distributions.
Everything is reported in the caller's private directory only.
"""
import json, sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr16", 7587588, "A", "T"
POS0 = POS1 - 1
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "custom_view.json")
HALF = 15
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def pileup_rows(bam, start0, end0):
    """Yield (refpos, read_name, qbase_forward, bq, qpos, aln) for every primary
    non-duplicate read base in [start0, end0)."""
    for col in bam.pileup(CHROM, start0, end0, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            qb = aln.query_sequence[qpos].upper()  # pysam 0.24.1: query_sequence is already reference-strand oriented (verified empirically)
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            yield p, aln, qb, bq, qpos


def consensus_map(bam, lo, hi, exclude_names=()):
    """Per-position consensus base + depth over [lo, hi), primary non-dup reads,
    optionally excluding specific read names from the consensus tally."""
    acc = {}
    for p, aln, qb, bq, qpos in pileup_rows(bam, lo, hi):
        if aln.query_name in exclude_names:
            continue
        c = acc.setdefault(p, {})
        c[qb] = c.get(qb, 0) + 1
        c["__d"] = c.get("__d", 0) + 1
    cons = {}
    for p, c in acc.items():
        best = max((k for k in c if k != "__d"), key=lambda k: c[k])
        cons[p] = dict(ref=best, depth=c["__d"], count=c[best])
    return cons


def sample_report(bam, name):
    d = {"sample": name}
    # ---- pass 1: local consensus (including alt reads) ----
    cons = consensus_map(bam, POS0 - HALF, POS0 + HALF + 1)
    site = cons.get(POS0, {})
    d["site_consensus"] = dict(base=site.get("ref"), depth=site.get("depth"))

    # ---- alt reads at the site ----
    alt_reads = []
    for p, aln, qb, bq, qpos in pileup_rows(bam, POS0, POS0 + 1):
        if p != POS0 or qb != ALT:
            continue
        mism = []
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            fwd = aln.query_sequence[qp].upper()  # reference-strand oriented
            c = cons.get(rp)
            if c and fwd != c["ref"]:
                mism.append(dict(pos=rp + 1, d_from_var=rp - POS0,
                                 consensus=c["ref"], read_base=fwd,
                                 bq=int(aln.query_qualities[qp]) if aln.query_qualities else None))
        alt_reads.append(dict(
            qname=aln.query_name, rev=aln.is_reverse, mapq=int(aln.mapping_quality),
            bq_var=bq, ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
            cigartuples=aln.cigartuples,
            nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
            mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
            mate_rev=aln.mate_is_reverse, template_len=aln.template_length,
            mismatches=mism))
    d["alt_reads"] = alt_reads
    altnames = {r["qname"] for r in alt_reads}

    # ---- 'other' base at the site ----
    others = []
    for p, aln, qb, bq, qpos in pileup_rows(bam, POS0, POS0 + 1):
        if p != POS0 or qb in (REF, ALT):
            continue
        others.append(dict(base=qb, bq=bq, mapq=int(aln.mapping_quality),
                           rev=aln.is_reverse,
                           nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None))
    d["other_bases"] = others

    # ---- window profile ----
    prof = {}
    for p2, c in sorted(cons.items()):
        pos1 = p2 + 1
        tally = {}
        bq_noncons = []
        for p, aln, qb, bq, qpos in pileup_rows(bam, POS0 - HALF, POS0 + HALF + 1):
            if p != p2:
                continue
            if qb != c["ref"]:
                tally[qb] = tally.get(qb, 0) + 1
                if bq is not None and qb != ALT:
                    bq_noncons.append(bq)
        prof[pos1] = dict(depth=c["depth"], consensus=c["ref"], n_cons=c["count"],
                          nonconsensus=tally,
                          noncons_bq=bq_noncons,
                          is_var=pos1 == POS1)
    d["window"] = prof

    # ---- ref-read BQ + NM distribution at the site ----
    bqs, nms, ed = [], [], []
    for p, aln, qb, bq, qpos in pileup_rows(bam, POS0, POS0 + 1):
        if p != POS0 or qb != REF or aln.query_name in altnames:
            continue
        bqs.append(bq)
        nms.append(int(aln.get_tag("NM")) if aln.has_tag("NM") else None)
        ed.append(min(qpos, (aln.query_length or 0) - 1 - qpos))
    d["ref_bq"] = dict(n=len(bqs), mean=round(st.mean(bqs), 2) if bqs else None,
                       median=st.median(bqs) if bqs else None, min=min(bqs) if bqs else None,
                       lt15=sum(1 for x in bqs if x < 15), lt20=sum(1 for x in bqs if x < 20),
                       low_list=sorted(x for x in bqs if x < 25))
    d["ref_nm"] = dict(n=len(nms), median=st.median([x for x in nms if x is not None]) if any(x is not None for x in nms) else None,
                       dist={str(k): sum(1 for x in nms if x == k) for k in sorted(set(x for x in nms if x is not None))})
    # end-distance distribution of ref reads (are ref reads also often near ends?)
    d["ref_end_dist_gt5"] = sum(1 for x in ed if x > 5)
    return d


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rep = {"tumor": sample_report(bt, "tumor"), "normal": sample_report(bn, "normal")}
    bt.close(); bn.close()
    with open(OUT, "w") as fh:
        json.dump(rep, fh, indent=2)

    for name in ("tumor", "normal"):
        d = rep[name]
        print(f"##### {name} #####")
        print(f"  site consensus: {d['site_consensus']}")
        print(f"  ALT READS ({len(d['alt_reads'])}):")
        for r in d["alt_reads"]:
            print(f"    {r['qname']} rev={r['rev']} mapq={r['mapq']} bq@var={r['bq_var']} "
                  f"aln={r['ref_start']}-{r['ref_end']} cig={r['cigartuples']} nm={r['nm']}")
            print(f"       mate_start={r['mate_start']} mate_rev={r['mate_rev']} tlen={r['template_len']}")
            for m in r["mismatches"]:
                print(f"       MISMATCH pos={m['pos']} d_var={m['d_from_var']} "
                      f"consensus={m['consensus']} read={m['read_base']} bq={m['bq']}")
        print(f"  other_bases: {d['other_bases']}")
        print(f"  ref_bq: {d['ref_bq']}")
        print(f"  ref_nm: {d['ref_nm']}")
        print(f"  window noise (non-consensus counts, excluding T at var site):")
        for pos1, w in d["window"].items():
            nc = w["nonconsensus"]
            if pos1 == POS1:
                nc = {k: v for k, v in nc.items() if k != ALT}
            if nc:
                flag = " <-- VARIANT SITE" if w["is_var"] else ""
                print(f"    pos={pos1} depth={w['depth']} cons={w['consensus']} "
                      f"noncons={nc} bqs={sorted(w['noncons_bq'])}{flag}")
    print(f"# full custom view -> {OUT}")


if __name__ == "__main__":
    main()