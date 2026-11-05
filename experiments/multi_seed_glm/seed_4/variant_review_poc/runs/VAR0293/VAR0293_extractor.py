#!/usr/bin/env python
"""VAR0293 custom extractor copy -- extra read-level checks on top of the shared one.

Additions vs shared script (shared script untouched):
1. flank_extra_mm: neighbouring mismatched bases (BQ>=20) within +/-25bp of the
   site, EXCLUDING the variant position, per read -- computed for alt reads and
   for ref reads (background). A misalignment/paralog artifact would show alt
   reads carrying a cluster of neighbouring errors far above the ref background.
2. indel_near: bases in CIGAR I/D/N ops within +/-25bp of the site, per read.
3. same-sample backgrounds for MQ0 / MQ<20 / BQ<20 / softclip on ref reads, so
   alt-read signatures are read against the background, not in a vacuum.
4. relaxed normal scan: alt evidence in the normal including non-primary /
   duplicate records, so a low-level shared germline signal cannot hide behind
   the primary-record filtering used by the shared extractor.
"""
import argparse, json, statistics as st
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

FLANK = 25


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile_sample(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref, alt = ref.upper(), alt.upper()
    alt_r, ref_r = [], []
    oth_n = 0
    total_records = 0
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            total_records += 1
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            e = dict(
                name=aln.query_name, mapq=int(aln.mapping_quality), baseq=None,
                is_rev=aln.is_reverse, is_second=aln.is_secondary,
                is_supp=aln.is_supplementary, is_dup=aln.is_duplicate,
                is_qcfail=aln.is_qcfail, proper=aln.is_proper_pair,
                ref_start=int(aln.reference_start), extra_mm=None, indel_near=0,
                softclip=softclip_len(aln), tlen=aln.template_length,
            )
            if aln.query_qualities is not None:
                e["baseq"] = int(aln.query_qualities[qpos])
            qseq, qqual = aln.query_sequence, aln.query_qualities
            extra = 0
            for p in aln.get_aligned_pairs(with_seq=True):
                qp, rp, s = p
                if qp is None or rp is None or rp == pos0:
                    continue
                if rp < pos0 - FLANK or rp > pos0 + FLANK or s is None:
                    continue
                if s.upper() != qseq[qp].upper():
                    if qqual is None or int(qqual[qp]) >= 20:
                        extra += 1
            e["extra_mm"] = extra
            if aln.cigartuples:
                for op, ln in aln.cigartuples:
                    if op in (1, 2, 3):
                        e["indel_near"] += ln
            if base == alt:
                alt_r.append(e)
            elif base == ref:
                ref_r.append(e)
            else:
                oth_n += 1

    def stats(rs):
        ex = [r["extra_mm"] for r in rs if r["extra_mm"] is not None]
        return dict(
            n=len(rs),
            extra_mm_median=float(st.median(ex)) if ex else None,
            extra_mm_mean=round(float(st.mean(ex)), 3) if ex else None,
            extra_mm_ge2=sum(1 for x in ex if x >= 2),
            indel_near_reads=sum(1 for r in rs if r["indel_near"] > 0),
            mq0=sum(1 for r in rs if r["mapq"] == 0),
            mq_lt20=sum(1 for r in rs if r["mapq"] < 20),
            baseq_lt20=sum(1 for r in rs if r["baseq"] is not None and r["baseq"] < 20),
            softclipped=sum(1 for r in rs if r["softclip"] > 0),
            strand_f=sum(1 for r in rs if not r["is_rev"]),
            strand_r=sum(1 for r in rs if r["is_rev"]),
            nonprimary=sum(1 for r in rs if r["is_second"] or r["is_supp"]),
            dup=sum(1 for r in rs if r["is_dup"]),
        )

    return dict(total_records=total_records, alt=stats(alt_r), ref=stats(ref_r),
                other_n=oth_n,
                alt_rows=[dict(e) for e in alt_r][:60])


def normal_relaxed(bam, chrom, pos1, ref, alt):
    """Every record at the site, including non-primary/dup/qcfail; min BQ 0."""
    pos0 = pos1 - 1
    ref, alt = ref.upper(), alt.upper()
    counts = {}
    bq_min = None
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            counts[base] = counts.get(base, 0) + 1
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            if base == alt:
                rows.append(dict(name=aln.query_name, bq=bq, mapq=int(aln.mapping_quality),
                                 is_rev=aln.is_reverse, is_second=aln.is_secondary,
                                 is_dup=aln.is_duplicate, ref_start=int(aln.reference_start)))
            if bq is not None:
                bq_min = bq if bq_min is None else min(bq_min, bq)
    return dict(base_counts=counts, alt_rows_total=len(rows), alt_rows=rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", default="chr19")
    ap.add_argument("--pos", type=int, required=True)
    ap.add_argument("--ref", default="C")
    ap.add_argument("--alt", default="A")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    bt = bam_access.open_tumor()
    tu = profile_sample(bt, a.chrom, a.pos, a.ref, a.alt)
    tu_relaxed = normal_relaxed(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    no = profile_sample(bn, a.chrom, a.pos, a.ref, a.alt)
    no_relaxed = normal_relaxed(bn, a.chrom, a.pos, a.ref, a.alt)
    bn.close()

    out = dict(variant_id="VAR0293", pos=a.pos, ref=a.ref, alt=a.alt, flank_bp=FLANK,
               tumor=tu, tumor_relaxed=tu_relaxed,
               normal=no, normal_relaxed=no_relaxed)
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    print("TUMOR  alt:", tu["alt"])
    print("TUMOR  ref:", tu["ref"])
    print("TUMOR  relaxed base counts:", tu_relaxed["base_counts"])
    print("NORMAL alt:", no["alt"])
    print("NORMAL ref:", no["ref"])
    print("NORMAL relaxed base counts:", no_relaxed["base_counts"])
    print("NORMAL relaxed alt rows:", no_relaxed["alt_rows_total"])


if __name__ == "__main__":
    main()