#!/usr/bin/env python
"""Deep-dive companion to extract_pileup_features.py for VAR0017 (chr13:21192501 A>G).

Added views beyond the shared extractor (which was run first as-is):
  - full per-alt-read detail: every mismatch position in the read (ref base derived from
    the local read consensus), its base quality, end distance
  - mate-pair detail for alt reads (mate start/mate MQ, insert size, proper pair)
  - local 21bp reference-context check (A-rich? homopolymer/LCR?) from consensus
  - window pileup: are alt reads' other mismatches shared with the rest of the pileup
    (misalignment signature) or unique?
  - overlap check between the two alt fragments
  - re-check normal at min_base_quality=0 for any trace of alt
"""
import os, sys, json, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr13", 21192501, "A", "G"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0017/deepdive.json"

report = {}

def fetch_reads(bam, chrom, start0, end0):
    return list(bam.fetch(chrom, start0, end0))

def build_consensus(reads, p0):
    """Derive reference base at p0 as majority base among primary reads."""
    counts = {}
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        pairs = [(rp, qp) for qp, rp in a.get_aligned_pairs(matches_only=True)
                 if qp is not None and rp is not None]
        if not pairs:
            continue
        refpos, qpos = zip(*pairs)
        if p0 in refpos:
            q = qpos[refpos.index(p0)]
            b = a.query_sequence[q]
            counts[b] = counts.get(b, 0) + 1
    return counts

def mismatches(aln, consensus):
    """All mismatch positions vs local consensus (base-level), with BQ and end dist."""
    out = []
    qlen = aln.query_length or len(aln.query_sequence)
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None:
            continue
        b = aln.query_sequence[qp].upper()
        refb = consensus.get(rp, "N")
        if refb not in ("N",) and b != refb:
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            out.append(dict(ref_pos=rp + 1, ref=refb, obs=b, bq=bq,
                            end_dist=min(qp, qlen - 1 - qp)))
    return out

for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    # window: 100bp each side to get context
    w0, w1 = POS0 - 100, POS0 + 101
    win_reads = fetch_reads(bam, CHROM, w0, w1)
    site_reads = fetch_reads(bam, CHROM, POS0, POS0 + 1)
    cons_win = {}
    for p in range(POS0 - 30, POS0 + 31):
        c = build_consensus(win_reads, p)
        if c:
            best = max(c.items(), key=lambda kv: kv[1])
            if best[1] >= 5:
                cons_win[p] = best[0]
    ctx = "".join(cons_win.get(p, "?") for p in range(POS0 - 10, POS0 + 11))
    site_counts = build_consensus(win_reads, POS0)

    alt_detail = []
    for a in site_reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qp = None
        for q2, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qp = q2
                break
        if qp is None:
            continue
        b = a.query_sequence[qp].upper()
        if b != ALT:
            continue
        qlen = a.query_length or len(a.query_sequence)
        mm = mismatches(a, cons_win)
        alt_detail.append(dict(
            qname=a.query_name, base=b, bq=int(a.query_qualities[qp]),
            mapq=int(a.mapping_quality), is_rev=bool(a.is_reverse),
            start=int(a.reference_start) + 1, end=int(a.reference_end),
            read_len=qlen, end_dist=min(qp, qlen - 1 - qp),
            cigar=a.cigarstring, nm=a.get_tag("NM") if a.has_tag("NM") else None,
            insert=int(a.template_length), mate_start=(int(a.next_reference_start) + 1),
            mate_mapq=int(a.mate_mapping_quality) if a.has_tag("MQ") else None,
            mism=list(mm),
        ))
    # base identities at site across all site reads (normal trace check)
    alt_reads = alt_detail
    # window mismatch profile for alt reads' mismatches: how many other reads share them
    shared = {}
    for r in alt_reads:
        for m in r["mism"]:
            p1 = m["ref_pos"]
            n_agree = 0
            for a in fetch_reads(bam, CHROM, p1 - 1, p1):
                pass
        # count other primary reads at p1 supporting ref base
    # simpler: for each mismatch position, count reads (primary, any base) via pileup
    mm_share = []
    for r in alt_reads:
        for m in r["mism"]:
            p1 = m["ref_pos"]
            col = bam.pileup(CHROM, p1 - 1, p1, truncate=True, stepper="nofilter",
                             max_depth=1000, min_base_quality=0, ignore_overlaps=False)
            counts = {}
            for c in col:
                if c.reference_pos != p1 - 1:
                    continue
                for pr in c.pileups:
                    al = pr.alignment
                    if al.is_secondary or al.is_supplementary or al.is_duplicate:
                        continue
                    if pr.query_position is None:
                        counts["del_or_skip"] = counts.get("del_or_skip", 0) + 1
                        continue
                    bb = al.query_sequence[pr.query_position].upper()
                    counts[bb] = counts.get(bb, 0) + 1
            mm_share.append(dict(who=r["qname"], pos=p1, **counts))
        break  # only one read's profile needed for pattern; do all below
    mm_share = []
    for r in alt_reads:
        for m in r["mism"]:
            p1 = m["ref_pos"]
            col = bam.pileup(CHROM, p1 - 1, p1, truncate=True, stepper="nofilter",
                             max_depth=1000, min_base_quality=0, ignore_overlaps=False)
            counts = {}
            for c in col:
                if c.reference_pos != p1 - 1:
                    continue
                for pr in c.pileups:
                    al = pr.alignment
                    if al.is_secondary or al.is_supplementary or al.is_duplicate:
                        continue
                    if pr.query_position is None:
                        counts["del_or_skip"] = counts.get("del_or_skip", 0) + 1
                        continue
                    bb = al.query_sequence[pr.query_position].upper()
                    counts[bb] = counts.get(bb, 0) + 1
            mm_share.append(dict(who=r["qname"], pos=p1, ref=m["ref"], obs=m["obs"], **counts))

    report[sample] = dict(
        site_base_counts=site_counts,
        ref_context_21bp={(POS1 - 10): cons_win.get(POS0 - 10)} if False else None,
        ref_context_span=ctx,
        context_center=(POS1),
        context_window={p: cons_win[p] for p in sorted(cons_win) if abs(p - POS0) <= 10},
        alt_details=alt_reads,
        alt_mismatch_pileup_share=mm_share,
    )
    bam.close()

# overlap between the two tumor alt reads
if len(report["tumor"]["alt_details"]) >= 2:
    a, b = report["tumor"]["alt_details"][:2]
    ov = min(a["end"], b["end"]) - max(a["start"], b["start"]) + 1
    report["tumor"]["alt_pair_overlap_bp"] = ov
    report["tumor"]["alt_same_fragment_family"] = (
        a["insert"] == b["insert"] and a["start"] == b["start"])

with open(OUT, "w") as f:
    json.dump(report, f, indent=1)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "alt_mismatch_pileup_share"}
                  for k, v in report.items()}, indent=1))
print("MISMATCH SHARE:")
print(json.dumps(report["tumor"]["alt_mismatch_pileup_share"], indent=1))