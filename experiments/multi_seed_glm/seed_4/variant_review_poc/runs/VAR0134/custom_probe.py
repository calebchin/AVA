#!/usr/bin/env python
"""Custom read-level probe for VAR0134 chr9:2503017 C>T.

Changes vs shared extractor (documented for the justification):
 - adds NM distribution of REF reads (misalignment comparison vs alt reads)
 - adds neighboring-base error context: for each alt read and a matched sample
   of ref reads, counts alt-adjacent +/-6bp mismatches vs REF base, and their BQs
 - adds presence/absence of reverse-strand coverage at the site
 - adds per-read detail for all reads covering the site (alt + selected ref),
   including local sequence context
 - adds a window view: pileup of mismatches across chr9:2502997-2503037 to see
   whether the alt base sits in an error cluster
"""
import json, sys, os, statistics as st
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr9", 2503017, "C", "T"
POS0 = POS1 - 1
WIN = 40  # bases around the site to inspect for a mismatch cluster


def read_at(bam, chrom, pos0):
    out = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.query_sequence is None:
                continue
            out.append((a, pr.query_position))
    return out


def ref_window(bam, chrom, pos0, win):
    """reference sequence around pos0, built from the reference-aligned portion
    of covering reads + embedded reference (works for CRAM without a reffile)."""
    left = max(0, pos0 - win)
    seq = {}
    for a in bam.fetch(chrom, left, pos0 + win + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        try:
            pairs = a.get_aligned_pairs(matches_only=True)
        except Exception:
            continue
        for p in pairs:
            rp, qp = p[0], p[1]
            if rp is None or qp is None or rp < left or rp > pos0 + win:
                continue
            rb = a.query_sequence[qp].upper()
            seq.setdefault(rp, Counter())[rb] += 1
    merged = "".join(seq[i].most_common(1)[0][0] if i in seq else "?" for i in range(left, pos0 + win + 1))
    return left, merged


def local_context(bam, alns, chrom, pos0, win, refseq, refleft):
    """Per-read counts of mismatches to reference within +/-win of pos0 and the
    reference base / BQ at pos0. Only well-modeled primary reads."""
    rows = []
    for a, qpos in alns:
        seq = a.query_sequence
        quals = a.query_qualities
        pairs = a.get_aligned_pairs(matches_only=True)
        mism = []
        for p in pairs:
            rp, qp = p[0], p[1]
            if rp is None or qp is None:
                continue
            if abs(rp - pos0) > win:
                continue
            rb = refseq[rp - refleft].upper()
            qb = seq[qp].upper()
            if qb != rb:
                bq = int(quals[qp]) if quals is not None else None
                mism.append((rp + 1, rb, qb, bq))
        at_site = [(m for m in mism if m[0] == POS1)]
        rows.append(dict(
            strand=("-" if a.is_reverse else "+"),
            mapq=int(a.mapping_quality),
            ref_start=int(a.reference_start),
            read_len=len(seq),
            nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
            pos0_bq=(int(quals[qpos]) if (qpos is not None and quals is not None) else None),
            pos0_qpos=qpos,
            n_mismatch_win=len(mism),
            mismatch_list=mism[:25],
            is_fwd=not a.is_reverse,
        ))
    return rows


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    report = {"variant_id": "VAR0134", "locus": f"{CHROM}:{POS1}"}

    for tag, bam in (("tumor", bt), ("normal", bn)):
        refleft, refseq = ref_window(bam, CHROM, POS0, WIN + 20)
        alns = read_at(bam, CHROM, POS0)
        base_reads = []
        for a, qpos in alns:
            b = a.query_sequence[qpos].upper() if qpos is not None else None
            bq = int(a.query_qualities[qpos]) if (qpos is not None and a.query_qualities is not None) else None
            base_reads.append(dict(base=b, bq=bq, strand=("-" if a.is_reverse else "+"),
                                   mapq=int(a.mapping_quality)))
        alt_rows = [r for r in base_reads if r["base"] == ALT]
        ref_reads = [(a, qpos) for a, qpos in alns
                     if qpos is not None and a.query_sequence[qpos].upper() == REF]
        ref_rows = local_context(bam, ref_reads, CHROM, POS0, WIN, refseq, refleft)
        alt_alns = [(a, qpos) for a, qpos in alns
                    if qpos is not None and a.query_sequence[qpos].upper() == ALT]
        alt_ctx = local_context(bam, alt_alns, CHROM, POS0, WIN, refseq, refleft)

        ref_nm = [r["nm"] for r in ref_rows if r["nm"] is not None]
        alt_nm = [r["nm"] for r in alt_ctx if r["nm"] is not None]
        ref_mm_win = [r["n_mismatch_win"] for r in ref_rows]
        alt_mm_win = [r["n_mismatch_win"] for r in alt_ctx]
        strands = Counter(r["strand"] for r in base_reads)
        # neighborhood pileup: count non-ref bases at each nearby position
        nbhd = {}
        for off in range(-WIN, WIN + 1):
            p = POS0 + off
            cnt = Counter()
            for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != p:
                    break
                for pr in col.pileups:
                    if pr.query_position is None:
                        continue
                    a = pr.alignment
                    if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                        continue
                    cnt[a.query_sequence[pr.query_position].upper()] += 1
            nbhd[POS0 + off + 1] = dict(cnt)
        mism_positions = {p + 1: c for p, c in nbhd.items()
                          if c and max(v for k, v in c.items() if k != "N") > 0.05 * sum(c.values())
                          and set(c) - {refseq[p + 1 - refleft].upper() if 0 <= p - refleft < len(refseq) else "?"}}
        report[tag] = dict(
            n_reads_at_site=len(base_reads),
            strand_counts=dict(strands),
            alt_rows=alt_ctx,
            ref_nm=dict(n=len(ref_nm), median=st.median(ref_nm) if ref_nm else None,
                        mean=round(st.mean(ref_nm), 2) if ref_nm else None,
                        p90=(sorted(ref_nm)[int(0.9 * (len(ref_nm) - 1))] if ref_nm else None),
                        max=max(ref_nm) if ref_nm else None),
            ref_mismatch_in_win=dict(n=len(ref_mm_win), median=st.median(ref_mm_win),
                                     mean=round(st.mean(ref_mm_win), 2),
                                     max=max(ref_mm_win)),
            alt_mismatch_in_win=dict(n=len(alt_mm_win),
                                     median=(st.median(alt_mm_win) if alt_mm_win else None),
                                     mean=(round(st.mean(alt_mm_win), 2) if alt_mm_win else None),
                                     max=(max(alt_mm_win) if alt_mm_win else None),
                                     list=alt_mm_win),
            neighborhood_nonref=nbhd,
        )
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_probe.json"), "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print("wrote custom_probe.json")
    bt.close(); bn.close()


if __name__ == "__main__":
    main()