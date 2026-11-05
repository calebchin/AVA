#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0284 (chr2:42934941 C>A).

Changes vs. the shared script (additions only):
  1. NM distribution of REF reads (baseline vs the alt reads' NM=1).
  2. Ref-read end-distance stats and read1/read2 breakdown of all reads (orientation context).
  3. MATE evidence via pysam AlignmentFile.mate(): for each alt read, if the mate spans
     the locus, record the mate's base there. A fragment whose mate shows REF while one
     end shows ALT = single-molecule error.
  4. read1/read2 identity of alt reads.
  5. Background scan in a +/-60 bp window: positions where forward-strand reads disagree
     with the column consensus while reverse-strand reads agree (strand-biased noise,
     damage/technology-artifact pattern).
  6. Trinucleotide context of alt/ref bases as observed in the reads.
Fresh AlignmentFile handles are opened per pass (remote streaming allows one pass each).
"""
import argparse, json, os, sys, statistics as st, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

def softclip_len(a):
    if a.cigartuples is None:
        return 0
    return sum(l for op, l in a.cigartuples if op == 4)

def nm_of(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None

def collect(bam, chrom, pos1):
    """Primary non-duplicate reads spanning pos1; returns dicts plus raw alignments for mates."""
    pos0 = pos1 - 1
    out = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            base = bq = end_dist = ctx = None
            if qpos is not None and a.query_sequence is not None:
                seq = a.query_sequence
                base = seq[qpos].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[qpos])
                qlen = a.query_length or len(seq)
                end_dist = min(qpos, qlen - 1 - qpos)
                if 0 < qpos < len(seq) - 1:
                    ctx = seq[qpos - 1:qpos + 2].upper()
            out.append(dict(rec=dict(base=base, bq=bq, mapq=int(a.mapping_quality),
                                is_rev=bool(a.is_reverse), is_read1=bool(a.is_read1),
                                end_dist=end_dist, nm=nm_of(a), softclip=softclip_len(a),
                                qname=a.query_name, ref_start=int(a.reference_start),
                                ref_end=int(a.reference_end), tlen=int(a.template_length or 0),
                                proper_pair=bool(a.is_proper_pair), ctx=ctx,
                                delskip=(qpos is None)),
                       aln=a))
    return out

def mate_view(bam, chrom, pos1, aln):
    """Base/strand of the mate at pos1, if the mate spans it."""
    try:
        m = bam.mate(aln)
    except (ValueError, OSError):
        return None
    if m is None:
        return None
    if m.is_secondary or m.is_supplementary:
        return None
    pos0 = pos1 - 1
    if not (m.reference_start <= pos0 < (m.reference_end or -1)):
        return dict(spans=False, is_rev=bool(m.is_reverse),
                    ref_start=int(m.reference_start), unmapped=bool(m.is_unmapped))
    for tp, qp in m.get_aligned_pairs(matches_only=True):
        if tp == pos0:
            return dict(spans=True, base=m.query_sequence[qp].upper(),
                        is_rev=bool(m.is_reverse), mapq=int(m.mapping_quality),
                        nm=nm_of(m), ref_start=int(m.reference_start))
    return dict(spans=False, is_rev=bool(m.is_reverse))

def window_background(bam, chrom, pos1, window=60):
    pos0 = pos1 - 1
    lo, hi = max(0, pos0 - window), pos0 + window
    flagged = []
    for col in bam.pileup(chrom, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, truncate=False):
        p = col.reference_pos
        if p >= hi:
            continue
        fwd = collections.Counter(); rev = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            (fwd if not a.is_reverse else rev)[a.query_sequence[qp].upper()] += 1
        tot = sum(fwd.values()) + sum(rev.values())
        if tot < 20:
            continue
        consensus = collections.Counter()
        consensus.update(fwd); consensus.update(rev)
        top, topn = consensus.most_common(1)[0]
        if topn / tot < 0.9:
            flagged.append(dict(pos=p + 1, consensus=top, frac=round(topn / tot, 3),
                                fwd=dict(fwd), rev=dict(rev)))
    return flagged

def profile(bam, chrom, pos1, ref, alt):
    reads = collect(bam, chrom, pos1)
    keyed = [d["rec"] for d in reads]
    base_reads = [r for r in keyed if r["base"] is not None]
    ref_r = [r for r in base_reads if r["base"] == ref]
    alt_r = [r for r in base_reads if r["base"] == alt]
    rec = dict(depth_primary=len(base_reads), ref_count=len(ref_r), alt_count=len(alt_r),
               other_count=sum(1 for r in base_reads if r["base"] not in (ref, alt)),
               vaf=round(len(alt_r) / len(base_reads), 4) if base_reads else None)
    rec["ref_nm"] = dict(n=len(ref_r),
                         mean=round(st.mean([r["nm"] or 0 for r in ref_r]), 3),
                         median=st.median([r["nm"] or 0 for r in ref_r]),
                         min=min(r["nm"] or 0 for r in ref_r),
                         max=max(r["nm"] or 0 for r in ref_r),
                         hist=dict(collections.Counter(r["nm"] for r in ref_r))) if ref_r else None
    rec["alt_nm_hist"] = dict(collections.Counter(r["nm"] for r in alt_r)) if alt_r else None
    rec["ref_end_dist"] = dict(median=st.median([r["end_dist"] for r in ref_r]),
                               le5=sum(1 for r in ref_r if r["end_dist"] <= 5),
                               le30=sum(1 for r in ref_r if r["end_dist"] <= 30)) if ref_r else None
    rec["all_reads_r1r2"] = dict(r1=sum(1 for r in keyed if r["is_read1"]),
                                 r2=sum(1 for r in keyed if not r["is_read1"]))
    rec["alt_r1r2"] = dict(r1=sum(1 for r in alt_r if r["is_read1"]),
                           r2=sum(1 for r in alt_r if not r["is_read1"]))
    rec["ref_r1r2"] = dict(r1=sum(1 for r in ref_r if r["is_read1"]),
                           r2=sum(1 for r in ref_r if not r["is_read1"]))
    rec["alt_trinuc_contexts"] = collections.Counter(r["ctx"] for r in alt_r if r["ctx"]).most_common()
    rec["ref_trinuc_contexts"] = collections.Counter(r["ctx"] for r in ref_r if r["ctx"]).most_common()
    return rec, reads

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    args = ap.parse_args()
    ref = args.ref.upper(); alt = args.alt.upper()
    report = dict(variant_id=args.variant_id, locus=f"{args.chrom}:{args.pos}",
                  ref=ref, alt=alt, note="modified extractor, extra features only")

    # pass 1: profiles
    bt = bam_access.open_tumor()
    prof_t, reads_t = profile(bt, args.chrom, args.pos, ref, alt)
    bt.close()
    bn = bam_access.open_normal()
    prof_n, reads_n = profile(bn, args.chrom, args.pos, ref, alt)
    bn.close()

    # pass 2: mate evidence for tumor alt reads (fresh handle)
    bt = bam_access.open_tumor()
    alt_alns = [d["aln"] for d in reads_t
                if not d["rec"]["delskip"] and d["rec"]["base"] == alt]
    mate_rows = []
    for d in reads_t:
        r = d["rec"]
        if r["base"] != alt or r["delskip"]:
            continue
        mate_rows.append(dict(qname=r["qname"], is_rev=r["is_rev"], is_read1=r["is_read1"],
                              bq=r["bq"], end_dist=r["end_dist"], nm=r["nm"], tlen=r["tlen"],
                              mate=mate_view(bt, args.chrom, args.pos, d["aln"])))
    bt.close()

    # pass 3: window background, tumor
    bt = bam_access.open_tumor()
    flags_t = window_background(bt, args.chrom, args.pos, 60)
    bt.close()
    # pass 4: window background, normal
    bn = bam_access.open_normal()
    flags_n = window_background(bn, args.chrom, args.pos, 60)
    bn.close()

    report["tumor"] = prof_t
    report["normal"] = prof_n
    report["tumor_alt_mates"] = mate_rows
    report["tumor_window_disagreements"] = flags_t
    report["normal_window_disagreements"] = flags_n
    with open(args.out, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    concise = dict(tumor=prof_t, normal=prof_n,
                   tumor_alt_mates=mate_rows,
                   n_flags_tumor=len(flags_t), tumor_flags=flags_t[:6],
                   n_flags_normal=len(flags_n), normal_flags=flags_n[:6])
    print(json.dumps(concise, indent=2, default=str))

if __name__ == "__main__":
    main()