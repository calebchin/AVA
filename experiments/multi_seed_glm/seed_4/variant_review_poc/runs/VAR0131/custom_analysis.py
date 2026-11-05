#!/usr/bin/env python
"""VAR0131 custom read-level investigation (extractor copy, modified).

Additional features beyond the shared extractor:
  1. full base-quality histogram at the site (ref + alt + normal) -- is BQ=11 systematic?
  2. per-read detail for the alt reads: full quality profile, mismatch positions/bases,
     mean read quality, position of variant within read, mate info, is_read1/2.
  3. low-BQ mismatch burden across ALL reads at the site (does T at low BQ recur as error?).
  4. alt count in each sample among read1/read2 -- fragment-level check.
  5. window context: mismatches at flanking positions among the same reads (error hotspot?).
"""
import os, sys, json, collections
import statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr10", 128607929, "C", "T"
POS0 = POS1 - 1
FLANK = 30  # window for context analysis


def bq_hist(bqs):
    h = collections.Counter(bqs)
    return dict(sorted(h.items()))


def site_reads(bam):
    """Yield (aln, qpos, base, bq, qlen) for every primary non-deleted read at POS0."""
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            out.append((aln, qpos, base, bq))
    return out


def read_detail(aln, qpos, base, bq):
    seq = aln.query_sequence
    quals = aln.query_qualities
    qlen = aln.query_length or len(seq)
    # per-read mismatches vs ref within aligned block
    mism = []
    for pairs in aln.get_aligned_pairs(with_seq=True):
        if pairs[1] is None or pairs[2] is None:
            continue
        rp, qp, refb = pairs
        if POS0 - FLANK <= rp <= POS1 - 1 + FLANK:
            qb = seq[qp].upper() if qp is not None else None
            if refb is not None and qb is not None and qb != refb.upper():
                mism.append(dict(ref_pos=rp + 1, ref=refb.upper(), read=qb,
                                 bq=int(quals[qp]) if quals is not None else None))
    return dict(
        qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
        strand=("-" if aln.is_reverse else "+"), read1=aln.is_read1, read2=aln.is_read2,
        q_start=qpos, q_len=qlen, end_dist=min(qpos, qlen - 1 - qpos),
        mean_bq=round(float(st.mean(quals)) if quals is not None else None, 1),
        min_bq=int(min(quals)) if quals is not None else None,
        ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
        nm=(aln.get_tag("NM") if aln.has_tag("NM") else None),
        mate_chr=(aln.next_reference_name if aln.next_reference_id >= 0 else None),
        proper_pair=aln.is_proper_pair,
        mismatches_in_flank=mism,
        bq_linspace=[int(q) for q in (quals[qpos:max(qpos + 1, qlen - 40)] if quals is not None else [])],
    )


def sample_report(bam, label):
    reads = site_reads(bam)
    prim = reads
    ref = [r for r in prim if r[2] == REF]
    alt = [r for r in prim if r[2] == ALT]
    oth = [r for r in prim if r[2] not in (REF, ALT)]
    rep = dict(sample=label, n=len(prim), n_ref=len(ref), n_alt=len(alt), n_oth=len(oth))
    rep["bq_hist_all"] = bq_hist([r[3] for r in prim if r[3] is not None])
    rep["bq_hist_ref"] = bq_hist([r[3] for r in ref])
    rep["n_ref_bq_lt20"] = sum(1 for r in ref if r[3] is not None and r[3] < 20)
    rep["n_ref_bq_lt25"] = sum(1 for r in ref if r[3] is not None and r[3] < 25)
    # strand x base of the low-BQ (<=20) reads
    rep["lowbq20_reads"] = [dict(base=r[2], bq=r[3],
                                 strand=("-" if r[0].is_reverse else "+"),
                                 read1=r[0].is_read1, ref_start=int(r[0].reference_start),
                                 end_dist=min(r[1], (r[0].query_length or 0) - 1 - r[1]))
                            for r in prim if r[3] is not None and r[3] <= 20]
    rep["alt_detail"] = [read_detail(a, q, b, q_) for a, q, b, q_ in alt]
    rep["oth_detail"] = [read_detail(a, q, b, q_) for a, q, b, q_ in oth]
    # error-candidate scan across window: for reads passing through FLANK window,
    # count non-ref mismatches at each ref position (error hotspot detector)
    hot = collections.Counter()
    hotlow = collections.Counter()
    win_start, win_end = POS0 - FLANK, POS1 - 1 + FLANK
    for aln in bam.fetch(CHROM, win_start, win_end):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        quals = aln.query_qualities
        for qp, rp, refb in aln.get_aligned_pairs(with_seq=True):
            if rp is None or qp is None or refb is None:
                continue
            if not (win_start <= rp <= win_end) or rp == POS0:
                continue
            qb = aln.query_sequence[qp].upper()
            if refb.upper() != qb:
                bq = int(quals[qp]) if quals is not None else 0
                hot[(rp + 1, refb.upper(), qb)] += 1
                if bq <= 20:
                    hotlow[(rp + 1, refb.upper(), qb)] += 1
    rep["window_mismatch_top"] = [{"pos": p, "ref": a, "obs": b, "n": n}
                                  for (p, a, b), n in hot.most_common(15)]
    rep["window_mismatch_lowbq_top"] = [{"pos": p, "ref": a, "obs": b, "n": n}
                                        for (p, a, b), n in hotlow.most_common(15)]
    return rep


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rep = {"tumor": sample_report(bt, "tumor"), "normal": sample_report(bn, "normal")}
    bt.close(); bn.close()
    out = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0131/custom_evidence.json"
    with open(out, "w") as f:
        json.dump(rep, f, indent=2)
    # console digest
    for s in ("tumor", "normal"):
        r = rep[s]
        print(f"== {s}: n={r['n']} ref={r['n_ref']} alt={r['n_alt']} oth={r['n_oth']}")
        print(f"   bq_hist_all={r['bq_hist_all']}")
        print(f"   ref_bq<20={r['n_ref_bq_lt20']} ref_bq<25={r['n_ref_bq_lt25']}")
        print(f"   lowBQ<=20 reads: {r['lowbq20_reads']}")
        print(f"   window mismatch hotspots: {r['window_mismatch_top']}")
        print(f"   window mismatch (BQ<=20 only): {r['window_mismatch_lowbq_top']}")
        for d in r["alt_detail"]:
            print(f"   ALT read: {json.dumps(d, default=str)[:800]}")
        for d in r["oth_detail"]:
            print(f"   OTH read: {json.dumps(d, default=str)[:500]}")


if __name__ == "__main__":
    main()