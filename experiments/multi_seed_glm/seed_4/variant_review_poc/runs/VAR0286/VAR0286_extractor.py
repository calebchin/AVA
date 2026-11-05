#!/usr/bin/env python
"""VAR0286 custom extractor (copy+extension of shared extract_pileup_features.py).
Extra features added (nothing in the shared script was modified):
  1. NM distribution of REF reads (per-sample baseline) and fraction of ref reads with NM<=5.
  2. Per-alt-read mismatch positions relative to the variant (clustering of mismatches
     near the variant site => misalignment artifact signature).
  3. Local read sequence context +/-10bp around the variant base in alt reads
     (homopolymer / low-complexity check) and in the pileup consensus.
  4. Overlapping-mate check: do two of the three alt fragments share start/end so that
     one molecule is counted twice? (distinct fragment starts say no, but verify ends).
  5. Window scan +/-30bp: any nearby position with another alt-like mismatch in the
     same alt reads (indicates locally misaligned read) and consensus ref/base there.
  6. Indel presence at the site in alt reads (CIGAR) as classic artifact signature.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 85701891, "G", "T"
POS0 = POS1 - 1
W = 30  # scan window +/- W bp


def build_consensus(bam, lo, hi):
    """Majority base at each reference position in [lo, hi) from primary reads.
    No FASTA available, so use pileup consensus as the reference proxy."""
    cons = {}
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < lo or p >= hi:
            continue
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
        if counts:
            cons[p] = (max(counts, key=counts.get), counts)
    return cons


def mismatch_positions(aln, cons, lo, hi):
    """List of (ref_pos, consensus_allele, read_allele, bq) mismatches vs consensus
    within [lo, hi], plus a rough del marker."""
    out = []
    q = aln.query_sequence
    quals = aln.query_qualities
    idx = 0
    rp = aln.reference_start
    if aln.cigartuples is None:
        return out
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):  # M/=/X
            for i in range(ln):
                if rp >= lo and rp < hi:
                    rb = cons.get(rp, (None,))[0]
                    qb = q[idx].upper() if idx < len(q) else None
                    if qb is not None and rb is not None and rb != qb:
                        bq = int(quals[idx]) if quals is not None else None
                        out.append((rp + 1, rb, qb, bq))
                idx += 1
                rp += 1
        elif op == 1:  # insertion
            if lo <= rp < hi:
                out.append((rp + 1, "ref", "ins", None))
            idx += ln
        elif op == 2:  # deletion
            if lo <= rp < hi:
                out.append((rp + 1, "ref", "del", None))
            rp += ln
        elif op == 4:
            idx += ln
        elif op == 3:  # N
            rp += ln
        elif op == 5:
            pass
        else:
            break
    return out


def fetch_refseq(bam, start, end):
    return bam.fetch(CHROM, max(start, 0), end + 1)


def scan_site(bam):
    refseq_full = fetch_refseq(bam, POS0 - W, POS0 + W)
    pos_ofs = POS1 - (POS0 - W) - 1  # index of variant in refseq_full
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            reads.append(pr.alignment)
    ref_reads, alt_reads, other = [], [], []
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = None
        # find query position of the variant by walking cigar
        rp = aln.reference_start
        idx = 0
        qpos = None
        if aln.cigartuples:
            for op, ln in aln.cigartuples:
                if op in (0, 7, 8):
                    if rp <= POS0 < rp + ln:
                        qpos = idx + (POS0 - rp)
                        break
                    idx += ln
                    rp += ln
                elif op == 1:
                    idx += ln
                elif op == 2:
                    rp += ln
                elif op == 4:
                    idx += ln
                elif op == 3:
                    rp += ln
        base = bq = None
        if qpos is not None and aln.query_sequence:
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        rec = dict(aln=aln, base=base, bq=bq, qpos=qpos, strand="-" if aln.is_reverse else "+",
                   mapq=int(aln.mapping_quality), start=int(aln.reference_start),
                   end=int(aln.reference_end) if aln.reference_end else None,
                   cigar=aln.cigarstring, nm=None)
        try:
            rec["nm"] = int(aln.get_tag("NM"))
        except KeyError:
            pass
        if base == REF:
            ref_reads.append(rec)
        elif base == ALT:
            alt_reads.append(rec)
        elif base is not None:
            other.append(rec)
    return refseq_full, pos_ofs, ref_reads, alt_reads, other


def summarize_ref(ref_reads):
    nms = [r["nm"] for r in ref_reads if r["nm"] is not None]
    return dict(n=len(ref_reads), nm_median=round(float(st.median(nms)), 2) if nms else None,
                nm_max=max(nms) if nms else None,
                frac_nm_le5=round(sum(1 for n in nms if n <= 5) / len(nms), 3) if nms else None,
                strand_f=sum(1 for r in ref_reads if r["strand"] == "+"))


def alt_detail(alt_reads, cons, lo, hi):
    rows = []
    for r in alt_reads:
        aln = r["aln"]
        mm = mismatch_positions(aln, cons, lo, hi)
        # mismatches within +/-10bp of the variant
        near = [m for m in mm if abs(m[0] - POS1) <= 10 and m[0] != POS1]
        ctx = None
        if r["qpos"] is not None:
            q = aln.query_sequence
            lo = max(0, r["qpos"] - 10)
            hi = min(len(q), r["qpos"] + 11)
            ctx = q[lo:hi]
        row = dict(strand=r["strand"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                   start=r["start"], end=r["end"], cigar=r["cigar"],
                   mism_in_window=len(mm), mism_within_10bp_of_site=near,
                   read_context_10bp=ctx,
                   has_indel_near=any(m for m in mm))
        rows.append(row)
    return rows


def main():
    out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0286/custom_features.json"
    report = dict(variant_id="VAR0286", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        cons = build_consensus(bam, POS0 - W, POS0 + W + 1)
        ref_reads, alt_reads, other = [], [], []
        for aln in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.reference_start is None or aln.reference_end is None:
                continue
            base = bq = None
            qpos = None
            rp = aln.reference_start
            idx = 0
            if aln.cigartuples:
                for op, ln in aln.cigartuples:
                    if op in (0, 7, 8):
                        if rp <= POS0 < rp + ln:
                            qpos = idx + (POS0 - rp)
                            break
                        idx += ln
                        rp += ln
                    elif op == 1:
                        idx += ln
                    elif op == 2:
                        rp += ln
                    elif op == 4:
                        idx += ln
                    elif op == 3:
                        rp += ln
            if qpos is not None and aln.query_sequence:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            if base == REF:
                ref_reads.append((aln, base, bq, qpos))
            elif base == ALT:
                alt_reads.append((aln, base, bq, qpos))
            elif base is not None:
                other.append((aln, base, bq, qpos))
        ref_recs = []
        for aln, base, bq, qpos in ref_reads:
            rec = dict(nm=None)
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            rec["strand"] = "-" if aln.is_reverse else "+"
            ref_recs.append(rec)
        alt_rows = []
        for aln, base, bq, qpos in alt_reads:
            nm = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                pass
            mm = mismatch_positions(aln, cons, POS0 - W, POS0 + W + 1)
            near = [m for m in mm if abs(m[0] - POS1) <= 10 and m[0] != POS1]
            ctx = None
            if qpos is not None:
                q = aln.query_sequence
                ctx = q[max(0, qpos - 10): qpos + 11]
            alt_rows.append(dict(strand="-" if aln.is_reverse else "+", bq=bq,
                                 mapq=int(aln.mapping_quality), nm=nm,
                                 start=int(aln.reference_start),
                                 end=int(aln.reference_end) if aln.reference_end else None,
                                 cigar=aln.cigarstring,
                                 mismatches_window=mm, mism_within_10bp=near,
                                 context_10bp=ctx))
        oth_rows = [dict(strand="-" if aln.is_reverse else "+", bq=bq, mapq=int(aln.mapping_quality),
                         start=int(aln.reference_start)) for aln, b, bq, qp in other]
        report[tag] = dict(
            ref_summary=summarize_ref(ref_recs),
            n_alt=len(alt_rows), n_other=len(oth_rows),
            alt_detail=alt_rows,
            other_detail=oth_rows,
            consensus_counts_at_site=cons.get(POS0),
        )
        bam.close()
    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    brief = {k: {kk: vv for kk, vv in v.items() if kk != "alt_detail"}
             for k, v in report.items() if k != "variant_id" and isinstance(v, dict)}
    print(json.dumps(brief, indent=2, default=str))
    for tag in ("tumor", "normal"):
        print(f"--- {tag} alt detail ---")
        for row in report[tag].get("alt_detail", []):
            print(json.dumps(row, default=str))
        print(f"--- {tag} other bases: {report[tag]['n_other']} ---")


if __name__ == "__main__":
    main()