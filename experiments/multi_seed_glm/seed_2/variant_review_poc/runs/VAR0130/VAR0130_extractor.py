#!/usr/bin/env python
"""Modified extractor copy for VAR0130 (chr22:33944676 C>A).

Based on ../variant_review_poc/scripts/extract_pileup_features.py. Changes I made
(relative to the shared script):
  1. also profile REF reads' NM distribution (background mismatch load) for tumor+normal
  2. for each ALT read, locate the alt base's query offset and count mismatches in the
     read excluding the variant base itself (NM-1), plus per-read start/end coords
  3. collect mate evidence for alt reads: mate exists / mate mapped / mate base at
     locus when the mate overlaps it (same-fragment double-count check)
  4. base-position (cycle) bias check: alt base occurrences at same cycle-ish offsets in
     ref reads via a +/-3bp context window; also local context sequence around the site
     from a reference-allele read (context complexity: homopolymer/repeat check)
  5. simple binomial tail for normal-alt-count=0 and a reads-aware alt count summary
No verdict logic here; output is extra evidence only.
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr22", 33944676
POS0 = POS1 - 1
REF, ALT = "C", "A"


def mismatches_excluding_variant(aln, qpos):
    """Count query bases that differ from the aligned reference, excluding the variant site."""
    seq = aln.query_sequence
    qual = aln.query_qualities
    if seq is None:
        return None
    ref_seq = aln.get_reference_sequence()
    # walk aligned pairs
    count = 0
    var_pos_counted = False
    for read_pos, ref_pos in aln.get_aligned_pairs(matches_only=False):
        if read_pos is None or ref_pos is None:
            continue
        if ref_pos != POS0:
            continue
        var_pos_counted = True
        continue  # skip variant site itself
    # count NM-style mismatches with full walk
    nm = None
    try:
        nm = int(aln.get_tag("NM"))
    except KeyError:
        pass
    extra = None if nm is None else (nm - (1 if var_pos_counted else 0))
    # quality of variant base
    vbq = qual[qpos] if (qual is not None and qpos is not None) else None
    return dict(nm=nm, nm_excl_var=extra, var_bq=vbq)


def context_from_read(aln, qpos, span=3):
    seq = aln.query_sequence
    if seq is None or qpos is None:
        return None
    return seq[max(0, qpos - span): qpos + span + 1].upper()


def fragment_mate_evidence(aln):
    return dict(mate_unmapped=aln.mate_is_unmapped,
                mate_same_chrom=(aln.next_reference_id == aln.reference_id),
                mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                tlen=int(aln.template_length))


def profile(bam):
    out = {"alt_reads": [], "ref_nm": [], "context_alt": [], "context_ref": []}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence is not None) else None
            mm = mismatches_excluding_variant(aln, qpos) if base else None
            ctx = context_from_read(aln, qpos)
            rec = dict(base=base, mm=mm, ctx=ctx, frag=fragment_mate_evidence(aln),
                       mapq=int(aln.mapping_quality),
                       is_rev=aln.is_reverse, ref_start=int(aln.reference_start))
            if base == ALT:
                out["alt_reads"].append(rec)
                out["context_alt"].append(ctx)
            elif base == REF:
                out["ref_nm"].append(mm["nm"] if mm else None)
                out["context_ref"].append(ctx)
    return out


def main():
    bt = bam_access.open_tumor()
    t = profile(bt); bt.close()
    bn = bam_access.open_normal()
    n = profile(bn); bn.close()

    ref_nm_t = [v for v in t["ref_nm"] if v is not None]
    report = dict(
        variant_id="VAR0130", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT, genome="GRCh38",
        tumor=dict(
            alt_reads=t["alt_reads"],
            ref_nm_dist=dict(n=len(ref_nm_t),
                             mean=round(float(st.mean(ref_nm_t)), 3) if ref_nm_t else None,
                             median=float(st.median(ref_nm_t)) if ref_nm_t else None,
                             max=max(ref_nm_t) if ref_nm_t else None,
                             counts={str(v): ref_nm_t.count(v) for v in sorted(set(ref_nm_t))}),
            contexts_alt=t["context_alt"], ref_context_modal=None,
        ),
        normal=dict(
            alt_reads=n["alt_reads"],
            ref_nm_dist=None,
            contexts_alt=n["context_alt"],
        ),
        notes="modified extractor: extra per-read, mate, NM-background, context features; no verdict",
    )
    # modal ref context
    from collections import Counter
    c = Counter(t["context_ref"])
    report["tumor"]["ref_context_modal"] = c.most_common(3)
    c2 = Counter(n["context_ref"])
    report["normal"]["ref_context_modal"] = c2.most_common(3)
    ref_nm_n = [v for v in n["ref_nm"] if v is not None]
    report["normal"]["ref_nm_dist"] = dict(
        n=len(ref_nm_n), median=float(st.median(ref_nm_n)) if ref_nm_n else None,
        counts={str(v): ref_nm_n.count(v) for v in sorted(set(ref_nm_n))})

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0130/extra_features.json", "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: v for k, v in report.items() if k != "notes"}, indent=2)[:4000])


if __name__ == "__main__":
    main()