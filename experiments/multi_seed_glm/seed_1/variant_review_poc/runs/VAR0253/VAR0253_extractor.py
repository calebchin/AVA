#!/usr/bin/env python
"""VAR0253 custom extractor. Derived from shared extract_pileup_features.py.

Changes vs the shared script (all additions, nothing removed):
  1. Mate-overlap check: for each alt read, does its mate also span the locus,
     and if so which base does the mate show (fragment-level ref/alt agreement)?
  2. Read1/read2 (first-in-pair) breakdown of alt reads.
  3. Local mismatch context: for alt reads vs ref reads, count mismatches and
     alt-matching bases in a +/-40bp window around the locus, to detect a
     misalignment island vs an isolated SNV.
  4. Alt-read query-position offsets (where the alt base sits along the read),
     and per-fragment grouping (fragment QNAME) so duplicate stacks are visible
     even when reference starts differ.
  5. Alt read IDs + positions of the alt base in read, and CIGAR strings.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")  # shared, read-only helper location
import bam_access

WINDOW = 40


def sc_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def fetch_reads(bam, chrom, pos1):
    pos0 = pos1 - 1
    out = []
    for aln in bam.fetch(chrom, pos0, pos0 + 1):
        if aln.reference_end is None:
            continue
        if not (aln.reference_start <= pos0 < aln.reference_end):
            continue
        out.append(aln)
    return out


def per_read(aln, pos0, ref, alt):
    pairs = aln.get_aligned_pairs(with_seq=False)
    qpos = [(p, q) for q, p in pairs if q is not None and p is not None]  # (ref_pos, query_pos)
    d = {p: q for p, q in qpos}
    q = d.get(pos0)
    base = bq = None
    if q is not None and aln.query_sequence is not None:
        base = aln.query_sequence[q].upper()
        bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else None
    try:
        nm = int(aln.get_tag("NM"))
    except KeyError:
        nm = None
    # local window mismatch count for this read
    lo, hi = pos0 - WINDOW, pos0 + WINDOW
    mism = 0
    for p, qq in qpos:
        if lo <= p <= hi:
            mj = majority_at(p)
            if mj is not None and aln.query_sequence[qq].upper() != mj:
                mism += 1
    return dict(
        qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
        rev=bool(aln.is_reverse), read1=bool(aln.is_read1), read2=bool(aln.is_read2),
        qpos=q, qlen=len(aln.query_sequence) if aln.query_sequence else None,
        end_dist=(min(q, len(aln.query_sequence) - 1 - q) if q is not None else None),
        nm=nm, softclip=sc_len(aln), dup=bool(aln.is_duplicate),
        sec=bool(aln.is_secondary), supp=bool(aln.is_supplementary),
        proper=bool(aln.is_proper_pair), ref_start=int(aln.reference_start),
        mate_start=(int(aln.next_reference_start) if aln.next_reference_start >= 0 else None),
        cigar=aln.cigarstring, win_mismatches=mism,
    )


def majority_at(p):
    v = ref_at.get(p)
    if not v:
        return None
    return max(v.items(), key=lambda kv: (kv[1], kv[0] == "N"))[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos0 = a.pos - 1
    ref = a.ref.upper(); alt = a.alt.upper()

    global ref_at
    ref_at = {}

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  chrom=a.chrom, pos=a.pos, ref=ref, alt=alt, genome="GRCh38",
                  window_bp=WINDOW, note="custom VAR0253 extractor; additions only")

    for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # build a reference consensus for the window from high-MQ ref reads so we
        # can judge local misalignment without any external reference file
        reads = fetch_reads(bam, a.chrom, a.pos)
        # collect window coverage from all reads spanning it
        for aln in bam.fetch(a.chrom, pos0 - WINDOW, pos0 + WINDOW + 1):
            if aln.mapping_quality < 50 or aln.is_secondary or aln.is_supplementary:
                continue
            for qq, p in aln.get_aligned_pairs(with_seq=False):
                if qq is None or p is None:
                    continue
                if pos0 - WINDOW <= p <= pos0 + WINDOW:
                    ref_at.setdefault(p, {}).setdefault(aln.query_sequence[qq].upper(), 0)
                    ref_at[p][aln.query_sequence[qq].upper()] += 1
        consensus = {p: max(v.items(), key=lambda kv: kv[1])[0] if len(v) == 1 or max(v.values()) > 2 * sorted(v.values())[-2] else max(v.items(), key=lambda kv: kv[1])[0]
                     for p, v in ref_at.items()}
        consensus.setdefault(pos0, ref)

        prim = [r for r in reads if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)]
        rows = [per_read(aln, pos0, ref, alt) for aln in prim]
        row_pairs = list(zip(rows, prim))
        alt_rows = [r for r, al in row_pairs if r["base"] == alt]
        ref_rows = [r for r in rows if r["base"] == ref]

        # mate-overlap check: pull the ACTUAL mate record of each alt read
        # (bam.mate()), never fetching the read itself back
        mate_info = []
        for r, aln_r in row_pairs:
            if r["base"] != alt:
                continue
            m = None
            try:
                mate = bam.mate(aln_r)
            except ValueError:
                mate = None
            if mate is not None and not mate.is_unmapped:
                p2q = {p: qq for qq, p in mate.get_aligned_pairs(with_seq=False)
                       if qq is not None and p is not None}
                covers = pos0 in p2q
                m = dict(qname=mate.query_name, covers_locus=covers,
                         base=(mate.query_sequence[p2q[pos0]].upper() if covers else None),
                         rev=bool(mate.is_reverse), mapq=int(mate.mapping_quality),
                         read1=bool(mate.is_read1),
                         mate_ref_start=int(mate.reference_start),
                         mate_ref_end=int(mate.reference_end) if mate.reference_end else None)
            mate_info.append(m)

        # local mismatch profile averaged over alt vs ref reads
        def prof(rs):
            return dict(n=len(rs),
                        win_mismatches_mean=round(st.mean([r["win_mismatches"] for r in rs]), 2) if rs else None)
        samp = dict(
            depth=len(prim), alt_count=len(alt_rows), ref_count=len(ref_rows),
            alt_read_table=[dict(
                qname=r["qname"], strand=("-" if r["rev"] else "+"), read1=r["read1"],
                bq=r["bq"], mapq=r["mapq"], qpos_in_read=r["qpos"], qlen=r["qlen"],
                end_dist=r["end_dist"], nm=r["nm"], softclip=r["softclip"],
                ref_start=r["ref_start"], mate_start=r["mate_start"],
                cigar=r["cigar"], win_mismatches=r["win_mismatches"],
                mate_same_locus=(m["base"] if m else None),
            ) for r in alt_rows],
            mate_evidence=mate_info,
            alt_read1_count=sum(1 for r in alt_rows if r["read1"]),
            alt_read2_count=sum(1 for r in alt_rows if r["read2"]),
            alt_win_mismatches=prof(alt_rows), ref_win_mismatches=prof(ref_rows),
            consensus_window_ref_count=1,
            local_consensus=({str(p): b for p, b in sorted(consensus.items())
                              if b != consensus.get(pos0) and p != pos0} if False else None),
            alt_frag_starts=len({r["ref_start"] for r in alt_rows}),
            alt_qnames=sorted({r["qname"] for r in alt_rows}),
        )
        report[sample] = samp
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    for s in ("tumor", "normal"):
        print(f"== {s}: depth={report[s]['depth']} alt={report[s]['alt_count']} "
              f"read1={report[s]['alt_read1_count']} read2={report[s]['alt_read2_count']} "
              f"altWinMM={report[s]['alt_win_mismatches']['win_mismatches_mean']} "
              f"refWinMM={report[s]['ref_win_mismatches']['win_mismatches_mean']}")
        for m in report[s]["mate_evidence"]:
            print("   mate:", m)


if __name__ == "__main__":
    main()