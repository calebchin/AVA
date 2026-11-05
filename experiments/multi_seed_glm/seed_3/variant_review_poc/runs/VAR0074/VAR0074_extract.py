#!/usr/bin/env python
"""VAR0074 custom extractor (copy of shared script, modified).
Changes vs shared extractor:
  * added per-read QNAME dedupe (mate over-counting check)
  * ref-read end_dist & MAPQ baselines to contextualize alt-read near-end clustering
  * local sequence context / neighboring-base mismatch scan around the locus from ref reads
  * indel burden within +/-10bp among tumor alt reads (misalignment check)
  * per-alt-read mate/bam_flag detail (MQ per strand)
  * alt-allele check at +-1,-2,+1,+2 neighbors across ALL reads (context error run)
"""
import json, os, statistics as st, sys
import pysam

WORK = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr1", 13378066, "C", "T"
POS0 = POS - 1


def fetch_local(bam, half=8):
    """All primary non-dup reads spanning POS0, with per-read detail in window."""
    out = []
    for aln in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        cigs = aln.cigartuples or []
        # map reference window -> query positions
        refp = aln.reference_start
        qp = 0
        win = {}
        indels = []  # (refpos, op, len)
        for op, ln in cigs:
            if op == 4:
                qp += ln
            elif op == 5:
                pass
            elif op in (0, 7, 8):
                for k in range(ln):
                    if refp + k >= POS0 - half and refp + k <= POS0 + half:
                        win[refp + k] = qp + k
                refp += ln
                qp += ln
            elif op in (1, 2):
                indels.append((refp, op, ln))
                if op == 1:
                    qp += ln
                else:
                    refp += ln
        out.append(dict(qname=aln.query_name, rev=aln.is_reverse,
                        mapq=int(aln.mapping_quality), indels=indels, win=win,
                        qstart=aln.reference_start,
                        qlen=len(aln.query_sequence),
                        seq=aln.query_sequence))
    return out


def context_report(bam, label, half=8):
    reads = fetch_local(bam, half)
    span = [r for r in reads if POS0 in r["win"]]
    # context bases
    ctx = {}
    for d in range(-half, half + 1):
        p = POS0 + d
        counts = {}
        for r in span:
            q = r["win"].get(p)
            if q is not None:
                b = r["seq"][q].upper()
                counts[b] = counts.get(b, 0) + 1
        ctx[d] = counts
    # ref-read baselines
    refspan = [r for r in span if r["win"].get(POS0) is not None and r["seq"][r["win"][POS0]].upper() == REF]
    altspan = [r for r in span if r["win"].get(POS0) is not None and r["seq"][r["win"][POS0]].upper() == ALT]
    ref_enddist = [min(r["win"][POS0], r["qlen"] - 1 - r["win"][POS0]) for r in refspan]
    ref_mapq = [r["mapq"] for r in refspan]
    alt_mapq_fwd = [r["mapq"] for r in altspan if not r["rev"]]
    ref_mapq_fwd = [r["mapq"] for r in refspan if not r["rev"]]
    # qname dedupe
    altqnames = {}
    for r in altspan:
        altqnames.setdefault(r["qname"], 0)
        altqnames[r["qname"]] += 1
    dupq = sum(1 for v in altqnames.values() if v > 1)
    # indel burden near locus
    def indelcnt(reads_):
        return sum(1 for r in reads_ if any(abs(p - POS0) <= 15 for p, op, ln in r["indels"]))
    return dict(
        sample=label,
        spanning_reads=len(span),
        context_bases={d: {b: c for b, c in sorted(ct.items(), key=lambda x: -x[1])}
                       for d, ct in ctx.items()},
        ref_n=len(refspan), alt_n=len(altspan),
        ref_enddist=dict(median=st.median(ref_enddist) if ref_enddist else None,
                         frac_near5=round(sum(d <= 5 for d in ref_enddist) / len(ref_enddist), 3) if ref_enddist else None,
                         frac_near30=round(sum(d <= 30 for d in ref_enddist) / len(ref_enddist), 3) if ref_enddist else None,
                         min=min(ref_enddist) if ref_enddist else None, max=max(ref_enddist) if ref_enddist else None),
        ref_mapq=dict(median=st.median(ref_mapq) if ref_mapq else None,
                      frac_lt20=round(sum(m < 20 for m in ref_mapq) / len(ref_mapq), 3) if ref_mapq else None),
        fwd_mapq=dict(ref_median=st.median(ref_mapq_fwd) if ref_mapq_fwd else None,
                      alt_median=st.median(alt_mapq_fwd) if alt_mapq_fwd else None),
        alt_fwd=len(altspan) - sum(1 for r in altspan if r["rev"]),
        alt_rev=sum(1 for r in altspan if r["rev"]),
        alt_qname_total=len(altqnames), alt_qname_dupfrags=dupq,
        alt_with_local_indel=indelcnt(altspan), ref_with_local_indel=indelcnt(refspan),
        alt_other_bases=[r["seq"][r["win"][POS0]].upper() for r in span
                         if r["win"].get(POS0) is not None
                         and r["seq"][r["win"][POS0]].upper() not in (REF, ALT)],
        alt_read_detail=[dict(q=r["qname"], rev=r["rev"], mapq=r["mapq"],
                              enddist=min(r["win"][POS0], r["qlen"] - 1 - r["win"][POS0]),
                              ndel=sum(1 for p, op, ln in r["indels"] if op == 2 and abs(p - POS0) <= 15),
                              nins=sum(1 for p, op, ln in r["indels"] if op == 1 and abs(p - POS0) <= 15))
                         for r in altspan],
    )


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rep = dict(variant_id="VAR0074", tumor=context_report(bt, "tumor"),
               normal=context_report(bn, "normal"))
    bt.close(); bn.close()
    with open(os.path.join(WORK, "VAR0074_custom.json"), "w") as fh:
        json.dump(rep, fh, indent=2, default=str)
    for s in ("tumor", "normal"):
        r = rep[s]
        print(f"== {s} ==")
        ctx = r["context_bases"]
        line = ""
        for d in range(-4, 5):
            v = ctx.get(d) or ctx.get(str(d)) or {}
            if v:
                b = max(v, key=v.get)
                line += f" {d}:{b}({v[b]}/{sum(v.values())})"
            else:
                line += f" {d}:-"
        print(" context (majority base):", line)
        print(f" ref_n={r['ref_n']} alt_n={r['alt_n']} alt fwd/rev={r['alt_fwd']}/{r['alt_rev']}")
        print(f" REF enddist: {r['ref_enddist']}")
        print(f" REF mapq med={r['ref_mapq']['median']} frac<20={r['ref_mapq']['frac_lt20']}")
        print(f" FWD mapq: ref_med={r['fwd_mapq']['ref_median']} alt_med={r['fwd_mapq']['alt_median']}")
        print(f" alt distinct qnames={r['alt_qname_total']} dup-frag qnames={r['alt_qname_dupfrags']}")
        print(f" loc indels alt/ref={r['alt_with_local_indel']}/{r['ref_with_local_indel']} other_bases={r['alt_other_bases']}")


if __name__ == "__main__":
    main()