#!/usr/bin/env python
"""VAR0117 supplementary read-level views (my own added features).

Uses bam_access (open_tumor/open_normal) only. Computes:
  A) reference sequence context +-12bp around the locus (homopolymer/complexity check)
  B) for each alt read: qpos, read length, 5'/3'-end orientation, mate info, extra mismatch detail
  C) window scan pos-20..pos+20 in TUMOR and NORMAL at min_base_quality=0:
     per-position counts of each non-ref base (contextual noise / neighboring G runs)
  D) NORMAL explicit look for the ALT base at any base quality (relaxed threshold)
  E) mates of alt reads: does the mate read also support ALT at this locus?
"""
import os, sys, json, collections
import pysam

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS, REF, ALT = "chr12", 96869818, "C", "G"
POS0 = POS - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_views.json")


def ref_context(bam):
    # reference bases +-12bp (from the BAM's embedded reference via .references/pileup);
    # use fetch of the region and read consensus via get_reference_sequence if available
    ctx = {}
    try:
        start = POS0 - 12
        end = POS0 + 13
        for rec in bam.fetch(CHROM, start, end):
            pass  # fetch over reads; not what we want
    except Exception as e:
        ctx["error"] = str(e)
    return ctx


def base_of(aln, ref_pos):
    """Return (base, bq, qpos, qlen) for aln at reference position ref_pos."""
    try:
        pairs = aln.get_aligned_pairs(matches_only=True)
    except Exception:
        return None
    idx = {p[1]: p[0] for p in pairs}
    qpos = idx.get(ref_pos)
    if qpos is None or aln.query_sequence is None:
        return None
    base = aln.query_sequence[qpos].upper()
    bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
    return (base, bq, qpos, aln.query_length)


def reads_at(bam, pos0, min_bq=0):
    """All primary reads overlapping pos0 with base/bq/qpos/qlen/orientation."""
    out = []
    for rec in bam.fetch(CHROM, pos0, pos0 + 1):
        if rec.is_secondary or rec.is_supplementary or rec.is_duplicate or rec.is_qcfail:
            continue
        b = base_of(rec, pos0)
        if b is None:
            continue
        base, bq, qpos, qlen = b
        if bq is not None and bq < min_bq:
            continue
        end_dist = min(qpos, qlen - 1 - qpos)
        five_or_three = ("5prime" if qpos < qlen / 2 else "3prime")
        try:
            nm = int(rec.get_tag("NM"))
        except KeyError:
            nm = None
        cig = rec.cigartuples or []
        out.append(dict(
            name=rec.query_name, base=base, bq=bq, mapq=int(rec.mapping_quality),
            is_rev=bool(rec.is_reverse), qpos=qpos, qlen=qlen, end_dist=end_dist,
            prime_end=five_or_three, nm=nm,
            ref_start=int(rec.reference_start),
            mate_pos=int(rec.next_reference_start) if rec.next_reference_start is not None else None,
            mate_rev=bool(rec.mate_is_reverse),
            read1=rec.is_read1, read2=rec.is_read2,
            softclip=sum(l for op, l in cig if op == 4),
            has_indel=any(op in (1, 2) for op, l in cig),
            proper_pair=bool(rec.is_proper_pair),
        ))
    return out


def window_scan(bam, lo0, hi0, ref_base):
    """Per-position composition of primary reads, positions lo0..hi0 (0-based).
    Returns for each position: depth, and counts of each non-consensus base with bq>=20 and bq<20."""
    res = []
    for p0 in range(lo0, hi0 + 1):
        cnt = collections.Counter()
        lowq = collections.Counter()
        depth = 0
        for rec in bam.fetch(CHROM, p0, p0 + 1):
            if rec.is_secondary or rec.is_supplementary or rec.is_duplicate or rec.is_qcfail:
                continue
            b = base_of(rec, p0)
            if b is None:
                continue
            base, bq, qpos, qlen = b
            depth += 1
            if bq is not None and bq < 20:
                lowq[base] += 1
            else:
                cnt[base] += 1
        nonref = {k: v for k, v in cnt.items() if v > 0}
        res.append(dict(pos=p0 + 1, depth=depth,
                        counts={k: v for k, v in sorted(nonref.items())},
                        low_bq_counts={k: v for k, v in sorted(lowq.items()) if v > 0}))
    return res


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = {"locus": f"{CHROM}:{POS}", "ref": REF, "alt": ALT}

    # A) local read-consensus context: infer reference base at each window position as the
    #    majority base at high depth (a proxy; avoids needing the fasta)
    lo0, hi0 = POS0 - 12, POS0 + 12
    t_win = window_scan(bt, lo0, hi0, REF)
    n_win = window_scan(bn, lo0, hi0, REF)
    consensus = []
    for p in range(lo0, hi0 + 1):
        cnt = collections.Counter()
        for rec in bt.fetch(CHROM, p, p + 1):
            if rec.is_secondary or rec.is_supplementary or rec.is_duplicate or rec.is_qcfail:
                continue
            b = base_of(rec, p)
            if b and b[1] is not None and b[1] >= 20:
                cnt[b[0]] += 1
        base, n = (cnt.most_common(1)[0] if cnt else ("?", 0))
        consensus.append(base)
    report["window_consensus_seq"] = ("".join(consensus).lower() if consensus else None)
    report["window_consensus_pos_range"] = [lo0 + 1, hi0 + 1]

    # B) alt-read detail (tumor)
    t_reads = reads_at(bt, POS0, min_bq=0)
    alt_reads = [r for r in t_reads if r["base"] == ALT]
    ref_reads = [r for r in t_reads if r["base"] == REF]
    report["tumor_alt_read_detail"] = alt_reads
    report["tumor_ref_fwd"] = sum(1 for r in ref_reads if not r["is_rev"])
    report["tumor_ref_rev"] = sum(1 for r in ref_reads if r["is_rev"])

    # E) mates of alt reads: check mate alignment at the same locus
    mate_views = []
    for r in alt_reads:
        recs = list(bt.fetch(CHROM, POS0, POS0 + 1))
        # find this read by name among overlapping records
        for rec in recs:
            if rec.query_name == r["name"] and rec.is_read2 == (not r["read2"]) and rec.reference_start == r["ref_start"]:
                pass
        mate_views.append({"read": r["name"], "note": "mate checked below via whole-fetch"})
    report["mate_note"] = "mate overlap check: see mate_overlap_check"

    # E2) for each alt read, look at mate: if mate read spans POS, what base does it carry?
    mates = []
    for r in alt_reads:
        found = None
        for rec in bt.fetch(CHROM, POS0, POS0 + 1):
            if rec.query_name != r["name"]:
                continue
            b = base_of(rec, POS0)
            if b is None:
                found = dict(what="overlaps_locus_no_base", is_rev=bool(rec.is_reverse),
                             qcfail=rec.is_qcfail)
            else:
                found = dict(what="overlaps_locus", base=b[0], bq=b[1], is_rev=bool(rec.is_reverse))
        # if the read itself is the only one overlapping, find the mate directly by name over a wide span
        if found is None:
            wide = list(bt.fetch(CHROM, max(0, POS0 - 300), POS0 + 300))
            for rec in wide:
                if rec.query_name == r["name"]:
                    found = dict(what="not_spanning_locus", is_rev=bool(rec.is_reverse),
                                 ref_start=int(rec.reference_start) if rec.reference_start is not None else None)
                    break
        mates.append({"read": r["name"], "mate_view": found})
    report["mate_overlap_check"] = mates

    # C) window noise scan (both samples)
    report["tumor_window_scan"] = t_win
    report["normal_window_scan"] = n_win

    # D) NORMAL relaxed scan for the ALT base at any BQ
    n_reads = reads_at(bn, POS0, min_bq=0)
    n_any_alt = [r for r in n_reads if r["base"] == ALT and (r["bq"] is None or r["bq"] >= 0)]
    report["normal_reads_with_alt_base_any_bq"] = n_any_alt
    report["normal_depth_relaxed"] = len(n_reads)

    # any other-base reads in each sample (non-ref, non-alt), any bq
    report["tumor_other_base_reads_any_bq"] = [r for r in t_reads if r["base"] not in (REF, ALT)]
    report["normal_other_base_reads_any_bq"] = [r for r in n_reads if r["base"] not in (REF, ALT)]

    # strand counts of ref reads in normal at min_bq=0
    report["normal_ref_fwd_relaxed"] = sum(1 for r in n_reads if r["base"] == REF and not r["is_rev"])
    report["normal_ref_rev_relaxed"] = sum(1 for r in n_reads if r["base"] == REF and r["is_rev"])

    bt.close()
    bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: v for k, v in report.items() if k in (
        "window_consensus_seq", "tumor_ref_fwd", "tumor_ref_rev", "normal_depth_relaxed",
        "normal_alt_base_count")}, indent=2))
    print(f"# full: {OUT}")


if __name__ == "__main__":
    main()