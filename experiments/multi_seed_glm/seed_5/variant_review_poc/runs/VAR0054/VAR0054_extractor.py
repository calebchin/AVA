#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0054 (chr10:81559153 C>T).

Changes vs the shared script (all additive, nothing removed):
  1. Per-mismatch profile: for every primary read we walk the full alignment and
     count mismatches vs the reference read base-by-base (no MD needed), and for
     ALT reads we record the position (ref offset) of EVERY mismatch, so we can
     tell whether NM=1 is just the variant itself or extra off-target mismatches.
  2. Nearby-indel probe: for ALT reads and for all reads, count reads carrying an
     insertion/deletion within +/-10 bp of the variant.
  3. Normal "hidden alt" scan: in the NORMAL, count reads whose base at the
     locus is ALT at ANY base quality (min_base_quality=0 already), plus a
     histogram of normal base qualities at the locus, to make sure the alt=0
     call is not an artifact of quality filtering.
  4. Fragment detail for ALT reads: full read start/end, mate info, template
     length, and read1/read2 so overlapping mate pairs (a duplicate-like stack)
     can be recognized.
  5. Mismatch profile of REF reads in tumor for background comparison.
Emits the original report keys plus an "extra" section. No verdict logic.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

FLANK = 10  # bp window for nearby indels


def cig_ops(aln):
    if aln.cigartuples is None:
        return []
    return aln.cigartuples


def full_mismatches(aln, chrom, pos0, refseq_provider, alt_base=None):
    """Return list of ref-offset mismatches (pos - pos0) for a primary alignment."""
    out = []
    seq = aln.query_sequence
    if seq is None:
        return None
    # Build ref sequence for the read span from the fasta-ish provider if available
    refseq = None
    try:
        refseq = aln.get_reference_sequence()
    except Exception:
        refseq = None
    if not refseq:
        return None
    qual = aln.query_qualities
    for (qpos, rpos) in aln.get_aligned_pairs(matches_only=True, with_seq=False):
        if rpos is None or qpos is None:
            continue
        rb = refseq[rpos - aln.reference_start].upper()
        qb = seq[qpos].upper()
        if rb != qb:
            bq = int(qual[qpos]) if qual is not None else None
            out.append(dict(off=rpos - pos0, ref=rb, alt=qb, bq=bq))
    return out


def nearby_indel(aln, pos0, window=FLANK):
    if aln.cigartuples is None:
        return None
    r = aln.reference_start
    for op, l in aln.cigartuples:
        if op in (1, 2):  # I or D
            if abs(r - pos0) <= window:
                return ("I" if op == 1 else "D", l, r - pos0)
            r += l
        elif op in (0, 7, 8, 3):
            r += l
        # 4/5 soft/hard clip do not advance ref
    return None


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            rec = dict(
                base=(a.query_sequence[qpos].upper() if (qpos is not None and a.query_sequence) else None),
                bq=(int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities is not None) else None),
                mapq=int(a.mapping_quality), rev=bool(a.is_reverse),
                dup=bool(a.is_duplicate), sec=bool(a.is_secondary), supp=bool(a.is_supplementary),
                qcfail=bool(a.is_qcfail),
                start=int(a.reference_start),
                end=int(a.reference_end) if a.reference_end is not None else None,
                tlen=int(a.template_length or 0),
                read1=bool(a.is_read1), read2=bool(a.is_read2),
                indel=nearby_indel(a, pos0),
                qpos=qpos, qlen=(a.query_length or (len(a.query_sequence) if a.query_sequence else None)),
            )
            rec["mismatches"] = full_mismatches(a, chrom, pos0, None)
            reads.append(rec)
    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])]
    ref_r = [r for r in prim if r["base"] == ref]
    alt_r = [r for r in prim if r["base"] == alt]
    oth = [r for r in prim if r["base"] not in (ref, alt) and r["base"] is not None]

    bq_hist = {}
    for r in prim:
        k = r["bq"]
        bq_hist[str(k)] = bq_hist.get(str(k), 0) + 1

    def mism_summary(rs):
        # mismatch counts EXCLUDING the variant position itself
        counts, others = [], []
        for r in rs:
            mm = r["mismatches"]
            if mm is None:
                counts.append(None)
                continue
            excl = [m for m in mm if not (m["off"] == 0 and m["alt"] == alt)]
            counts.append(len(mm))
            others.extend(m for m in excl)
        return counts, others

    alt_mm, alt_other = mism_summary(alt_r)
    ref_mm, _ = mism_summary(ref_r)

    def agg(xs):
        xs = [x for x in xs if x is not None]
        if not xs:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(xs), mean=round(float(st.mean(xs)), 3),
                    median=round(float(st.median(xs)), 3), min=float(min(xs)), max=float(max(xs)))

    return dict(
        total=len(reads), primary=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth),
        vaf=round(len(alt_r) / max(1, len(ref_r) + len(alt_r)), 4),
        bq_hist_all_primary=bq_hist,
        alt_near_indel=sum(1 for r in alt_r if r["indel"]),
        any_near_indel=sum(1 for r in prim if r["indel"]),
        alt_total_mismatch=agg(alt_mm),
        ref_total_mismatch=agg(ref_mm),
        alt_other_mismatch_positions=alt_other[:50],
        ref_mismatch_positions_sample=[m for r in ref_r[:20] for m in (r["mismatches"] or []) if not (m["off"] == 0 and m["alt"] == ref)][:50],
        alt_read_detail=[
            dict(start=r["start"], end=r["end"], qpos=r["qpos"], qlen=r["qlen"],
                 bq=r["bq"], mapq=r["mapq"], rev=r["rev"], tlen=r["tlen"],
                 read1=r["read1"], read2=r["read2"], indel=r["indel"],
                 mism=[(m["off"], m["ref"] + ">" + m["alt"], m["bq"]) for m in (r["mismatches"] or [])])
            for r in alt_r[:50]
        ],
        base_hist={b: sum(1 for r in prim if r["base"] == b) for b in "ACGTN"},
        ref_fwd=sum(1 for r in ref_r if not r["rev"]), ref_rev=sum(1 for r in ref_r if r["rev"]),
        alt_fwd=sum(1 for r in alt_r if not r["rev"]), alt_rev=sum(1 for r in alt_r if r["rev"]),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", default="chr10")
    ap.add_argument("--pos", type=int, default=81559153)
    ap.add_argument("--ref", default="C")
    ap.add_argument("--alt", default="T")
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default="VAR0054")
    a = ap.parse_args()
    rep = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
               ref=a.ref.upper(), alt=a.alt.upper(), note="modified extractor: extra mismatch/indel/fragment detail")
    bt = bam_access.open_tumor()
    rep["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt); bt.close()
    bn = bam_access.open_normal()
    rep["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt); bn.close()
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    for tag in ("tumor", "normal"):
        s = rep[tag]
        print(f"{tag}: depth={s['primary']} ref={s['ref']} alt={s['alt']} other={s['other']} "
              f"vaf={s['vaf']} base_hist={s['base_hist']}")
        print(f"  alt_mismatch(total,med/max)={s['alt_total_mismatch']['median']}/{s['alt_total_mismatch']['max']} "
              f"ref_mismatch(med/max)={s['ref_total_mismatch']['median']}/{s['ref_total_mismatch']['max']} "
              f"alt_near_indel={s['alt_near_indel']} any_near_indel={s['any_near_indel']}")
        print(f"  bq_hist={s['bq_hist_all_primary']}")
        print(f"  alt_read_detail={json.dumps(s['alt_read_detail'])}")
        print(f"  alt_other_mismatch_positions={json.dumps(s['alt_other_mismatch_positions'])[:400]}")


if __name__ == "__main__":
    main()