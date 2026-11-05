#!/usr/bin/env python
"""VAR0017 custom follow-up extractor (copy of shared script, extended).

Changes vs the shared extract_pileup_features.py:
  1. Dump a FULL per-read table at the locus for TUMOR and NORMAL, not just alt
     reads (base, BQ, MQ, NM, end_dist, read length, strand, ref_start).
  2. Compare alt-read NM against the background NM distribution of REF reads.
  3. Detail for the NORMAL's "other base" read(s).
  4. Neighbourhood scan (+/-60bp) in ONE forward pileup pass: per-position
     non-reference read counts, to detect a local error hotspot vs a
     single-site event. (One forward pass because the bam_access handle
     streams and cannot re-seek backwards.)
  5. Per-alt-read deep dive: read sequence mismatch map vs neighbourhood
     consensus, and mate-read concordance at the locus.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter, defaultdict
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS1 = 21192501
POS0 = POS1 - 1
CHROM = "chr13"
REF, ALT = "A", "G"
FLANK = 60
COMP = str.maketrans("ACGTN", "TGCAN")


def prim_flags(aln):
    return not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or aln.is_unmapped)


def norm_base(aln, qpos):
    # BAM-stored query_sequence is already in reference-forward orientation
    return aln.query_sequence[qpos].upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    report = dict(variant_id="VAR0017", locus=f"{CHROM}:{POS1}", window_bp=FLANK)

    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    samples = {}
    for tag, bam in (("tumor", bt), ("normal", bn)):
        # PASS 1: fetch window reads (forward direction only)
        win = [aln for aln in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1) if prim_flags(aln)]
        _p = list(win[0].get_aligned_pairs(matches_only=True)) if win else []
        print("DEBUG", tag, "win_size", len(win), "pairs0", len(_p), _p[:3], file=sys.stderr)
        cnt = defaultdict(Counter)
        for aln in win:
            if aln.query_sequence is None or aln.is_reverse:
                continue
            for qpos, rpq in aln.get_aligned_pairs(matches_only=True):
                if rpq is None or qpos is None or not (POS0 - FLANK <= rpq < POS0 + FLANK + 1):
                    continue
                cnt[rpq][aln.query_sequence[qpos].upper()] += 1
        print("DEBUG", tag, "cnt_len", len(cnt), "cnt_locus", cnt[POS0],
              "first_read", (win[0].query_name, int(win[0].reference_start), win[0].is_reverse,
                             None if win[0].query_sequence is None else len(win[0].query_sequence),
                             None if win[0].query_sequence is None else win[0].query_sequence[:20]),
              file=sys.stderr)
        refseq = {p: (cnt[p].most_common(1)[0][0] if cnt[p] else "N")
                  for p in range(POS0 - FLANK, POS0 + FLANK + 1)}
        cons_locus = refseq[POS0]

        # locus read table built from the fetched alignments (no second pileup)
        reads = []
        for aln in win:
            qp = None
            if aln.query_sequence is None:
                continue
            for qpos, rpq in aln.get_aligned_pairs(matches_only=True):
                if rpq == POS0:
                    qp = qpos
                    break
            if qp is None:
                continue
            base = norm_base(aln, qp)
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            reads.append(dict(qname=aln.query_name, base=base, bq=bq,
                              mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                              end_dist=min(qp, qlen - 1 - qp), read_len=qlen,
                              nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                              softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                              ref_start=int(aln.reference_start)))
        prim_r = reads
        ref_r = [r for r in prim_r if r["base"] == REF]
        alt_r = [r for r in prim_r if r["base"] == ALT]
        oth_r = [r for r in prim_r if r["base"] not in (REF, ALT)]
        nms_ref = [r["nm"] for r in ref_r if r["nm"] is not None]
        read_len = Counter(r["read_len"] for r in prim_r)

        # PASS 2: one window-wide pileup for per-position non-ref counts (incl. locus check)
        col_counts = {}
        for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            p = col.reference_pos
            c = Counter()
            for pu in col.pileups:
                aln = pu.alignment
                if not prim_flags(aln):
                    continue
                qp = pu.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                c[norm_base(aln, qp)] += 1
            col_counts[p] = c
        print("DEBUG", tag, "POS0", POS0, "FLANK", FLANK, "region", (POS0 - FLANK, POS0 + FLANK + 1),
              "cols", (min(col_counts), max(col_counts)), "n", len(col_counts), file=sys.stderr)

        scan = {}
        for p, c in sorted(col_counts.items()):
            refb = refseq.get(p, "N")
            total = sum(c.values())
            nonref = {b: n for b, n in c.items() if b != refb}
            if nonref:
                scan[p + 1] = dict(ref=refb, depth=total, nonref=nonref,
                                   max_nonref_frac=round(max(nonref.values()) / total, 3))
        s = dict(
            primary_depth=len(prim_r), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
            locus_consensus=cons_locus, read_len_dist=dict(read_len),
            ref_nm_dist=sorted(Counter(nms_ref).items()),
            ref_nm_mean=round(float(st.mean(nms_ref)), 2) if nms_ref else None,
            other_base_reads=[dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                                   strand=("-" if r["is_rev"] else "+"), end_dist=r["end_dist"],
                                   ref_start=r["ref_start"]) for r in oth_r[:20]],
            full_read_table=[dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                                  strand=("-" if r["is_rev"] else "+"), read_len=r["read_len"],
                                  end_dist=r["end_dist"], ref_start=r["ref_start"],
                                  softclip=r["softclip"]) for r in prim_r],
            neighbourhood_nonref=scan,
            n_neighbour_nonref_positions=len(scan),
            neighbourhood_max_nonref_frac=max((v["max_nonref_frac"] for v in scan.values()), default=None),
            pileup_locus_check=dict(ref=refseq[POS0], counts=dict(col_counts.get(POS0, {}))),
        )

        # PASS 3 (data already in memory): alt-read mismatch maps + mate concordance
        by_name = defaultdict(list)
        for aln in win:
            by_name[aln.query_name].append(aln)
        alt_detail = []
        for aln in win:
            qp = None
            if aln.query_sequence is None:
                continue
            for qpos, rpq in aln.get_aligned_pairs(matches_only=True):
                if rpq == POS0:
                    qp = qpos
                    break
            if qp is None or norm_base(aln, qp) != ALT:
                continue
            mm = []
            for qpos, rpq in aln.get_aligned_pairs(matches_only=True):
                if rpq is None or qpos is None or not (POS0 - FLANK <= rpq < POS0 + FLANK + 1):
                    continue
                rb = refseq[rpq]
                qb = aln.query_sequence[qpos].upper()
                if qb != rb:
                    mm.append(dict(pos=rpq + 1, ref=rb, read=qb,
                                   bq=(int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None)))
            mates = []
            for m in by_name.get(aln.query_name, []):
                if m.reference_start == aln.reference_start and m.is_reverse == aln.is_reverse:
                    continue
                mq = None
                if m.query_sequence is not None:
                    for qpos, rpq in m.get_aligned_pairs(matches_only=True):
                        if rpq == POS0:
                            mq = (norm_base(m, qpos),
                                  int(m.query_qualities[qpos]) if m.query_qualities is not None else None)
                            break
                mates.append(dict(strand=("-" if m.is_reverse else "+"),
                                  ref_start=int(m.reference_start),
                                  base_at_locus=(mq[0] if mq else None),
                                  bq_at_locus=(mq[1] if mq else None)))
            alt_detail.append(dict(
                qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                mapq=int(aln.mapping_quality),
                nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                mismatches_121bp=mm, n_mismatches=len(mm), mate_reads=mates))
        s["alt_read_deep_detail"] = alt_detail
        samples[tag] = s

    bt.close(); bn.close()
    report["samples"] = samples
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print("wrote", a.out)


if __name__ == "__main__":
    main()