#!/usr/bin/env python
"""Supplemental read-level views for VAR0106 chr2:26144683 A>G (agent-modified copy).

Derived features beyond the shared extractor:
  1. NM / softclip distribution of REF reads at the locus (baseline for alt reads' NM).
  2. +/-20bp window: per-read mismatch counts vs the MD-tag reference, and window
     positions mismatched by >=2 reads (shared local errors = noisy region).
  3. Insertions/deletions within +/-20bp among covering reads.
  4. Mate/fragment info for alt reads (proper pair, mate anchor distance).
Reference sequence comes only from the reads' own MD tags (blind-safe: alignment
data only, no external files).
"""
import sys, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr2", 26144683, "A", "G"
POS0 = POS1 - 1
WIN = 20


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 2),
                median=round(float(st.median(vals)), 2),
                min=min(vals), max=max(vals))


def profile_reads(aln, qpos):
    qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
    base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
    bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None
    try:
        nm = int(aln.get_tag("NM"))
    except KeyError:
        nm = None
    sc = sum(l for op, l in (aln.cigartuples or []) if op == 4)
    win_mm, dels_near, ins_near = [], [], []
    try:
        full = aln.get_aligned_pairs(matches_only=False)
        matched = aln.get_aligned_pairs(matches_only=True, with_seq=True)
    except Exception:
        full, matched = [], []
    has_md = bool(matched) and not any(rseq is None for _, _, rseq in matched)
    for qp, rp, rseq in matched:
        if rseq is None or qp is None:
            continue
        if isinstance(rp, int) and abs(rp - POS0) <= WIN:
            if rseq.upper() != aln.query_sequence[qp].upper():
                win_mm.append(rp)
    refpos_by_q = {}
    for qp, rp in full:
        if isinstance(qp, int) and isinstance(rp, int) and rp >= 0:
            refpos_by_q[qp] = rp
    for qp, rp in full:
        if qp is None and isinstance(rp, int) and abs(rp - POS0) <= WIN + 2:
            dels_near.append(rp)
        if rp is None and isinstance(qp, int):
            anchor = refpos_by_q.get(qp - 1)
            if anchor is not None and abs(anchor - POS0) <= WIN + 2:
                ins_near.append(anchor)
    return dict(base=base, bq=bq, mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                nm=nm, softclip=sc, start=int(aln.reference_start), qlen=qlen, qpos=qpos,
                proper=bool(aln.is_proper_pair),
                mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                has_md=has_md, win_mm_positions=win_mm,
                win_mm_excl_site=sum(1 for p in win_mm if p != POS0),
                dels_near=dels_near, ins_near=list(set(ins_near)))


def profile(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            reads.append(profile_reads(aln, pr.query_position))
    ref_r = [r for r in reads if r["base"] == REF]
    alt_r = [r for r in reads if r["base"] == ALT]
    oth_r = [r for r in reads if r["base"] not in (REF, ALT) and r["base"] is not None]
    cnt = Counter()
    for r in reads:
        for p in set(r["win_mm_positions"]) - {POS0}:
            cnt[p] += 1
    shared_mm = [dict(pos=p + 1, n_reads=n) for p, n in sorted(cnt.items()) if n >= 2]
    return dict(
        has_md_any=any(r["has_md"] for r in reads),
        n_primary=len(reads),
        ref_count=len(ref_r), alt_count=len(alt_r), oth_count=len(oth_r),
        ref_nm=agg([r["nm"] for r in ref_r]),
        ref_softclip=agg([r["softclip"] for r in ref_r]),
        ref_win_mm_excl_site=agg([r["win_mm_excl_site"] for r in ref_r]),
        ref_hist_win_mm=dict(Counter(r["win_mm_excl_site"] for r in ref_r)),
        oth_bases=[dict(base=r["base"], bq=r["bq"], mapq=r["mapq"], nm=r["nm"], rev=r["rev"],
                        end_dist=min(r["qpos"], r["qlen"] - 1 - r["qpos"]) if r["qpos"] is not None else None)
                   for r in oth_r],
        alt_detail=[dict(strand="-" if r["rev"] else "+", bq=r["bq"], mapq=r["mapq"], nm=r["nm"],
                         softclip=r["softclip"],
                         end_dist=min(r["qpos"], r["qlen"] - 1 - r["qpos"]) if r["qpos"] is not None else None,
                         start=r["start"], qlen=r["qlen"], qpos=r["qpos"], proper_pair=r["proper"],
                         mate_start=r["mate_start"], win_mm_excl_site=r["win_mm_excl_site"],
                         win_mm_positions=[p + 1 for p in r["win_mm_positions"]],
                         dels_near=r["dels_near"], ins_near=r["ins_near"])
                    for r in alt_r],
        shared_window_mismatches=shared_mm,
        indel_reads=[dict(base=r["base"], dels_near=r["dels_near"], ins_near=r["ins_near"])
                     for r in reads if r["dels_near"] or r["ins_near"]],
    )


def main():
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        out[tag] = profile(bam)
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0106/custom_evidence.json", "w") as fh:
        json.dump(out, fh, indent=2)
    for tag, d in out.items():
        print(f"== {tag}: md={d.get('has_md_any')} n={d.get('n_primary')} ref={d.get('ref_count')} "
              f"alt={d.get('alt_count')} oth={d.get('oth_count')}")
        print(f"   refNM={d['ref_nm']} refSoftclip={d['ref_softclip']}")
        print(f"   refWinMM(excl site)={d['ref_win_mm_excl_site']} hist={d['ref_hist_win_mm']}")
        print(f"   oth={d['oth_bases']}")
        print(f"   sharedWinMM={d['shared_window_mismatches'][:12]}")
        print(f"   indelReads={d['indel_reads'][:10]}")
        for r in d["alt_detail"]:
            print("   ALT", r)


if __name__ == "__main__":
    main()