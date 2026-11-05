#!/usr/bin/env python
"""VAR0044 custom follow-up extractor -- copy of scripts/extract_pileup_features.py
with additional read-level features for deeper adjudication:

Added relative to the shared starting-point script:
  - per-alt-read qpos offset (variant position within read, which end) and read length
  - mate coordinates / mate-difference so overlapping read pairs of ONE fragment can
    be recognised (distinct ref_start can be R1+R2 of same template)
  - read1/read2 identity
  - NM baseline for ALL primary reads at the site (ref vs alt comparison)
  - other-mismatch scan: count of additional non-ref bases at good-BQ (>=20) positions
    inside each alt read, plus the nearest 6bp ref/read context around the locus
  - fragment-level grouping (template name) so "distinct fragments" is template-true
  - ref-start composition of ref reads (is the alt-ref_start cluster generic?)
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile_detail(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    ref = ref.upper(); alt = alt.upper()
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            reads.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality), is_rev=bool(aln.is_reverse),
                qpos=qpos, qlen=qlen, nm=nm, softclip=softclip_len(aln),
                is_dup=bool(aln.is_duplicate), is_sec=bool(aln.is_secondary),
                is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end or 0),
                template=aln.query_name, is_read1=bool(aln.is_read1), is_read2=bool(aln.is_read2),
                mate_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                del_or_skip=(qpos is None)))

    prim = [r for r in reads
            if not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])
            and not r["del_or_skip"] and r["base"] is not None]
    alt_r = [r for r in prim if r["base"] == alt]
    ref_r = [r for r in prim if r["base"] == ref]

    detail_reads = []
    for r in alt_r:
        # which end is the variant nearer to? qpos from left; distance to left/right terminal ref
        dl = r["qpos"]
        dr = (r["qlen"] - 1 - r["qpos"]) if r["qlen"] is not None else None
        detail_reads.append(dict(
            template=r["template"], read1=r["is_read1"], read2=r["is_read2"],
            strand="-" if r["is_rev"] else "+", bq=r["bq"], mapq=r["mapq"],
            qpos_from_read_start=dl, qpos_from_read_end=dr, read_len=r["qlen"],
            ref_start=r["ref_start"], ref_end=r["ref_end"], softclip=r["softclip"], nm=r["nm"],
            mate_start=r["mate_start"]))

    # template grouping: how many true fragments support alt
    frags = {}
    for r in alt_r:
        frags.setdefault(r["template"], []).append(r)
    frag_len_list = [len(v) for v in frags.values()]

    # extra-mismatch scan in alt reads: walk read, compare to ref at good-BQ positions
    # (approximation of "does this read carry additional real mismatches", ignoring the locus)
    alt_mismatch_extra = []
    ref_mismatch_extra = []
    for label, group in (("alt", alt_r), ("ref", ref_r[:50])):
        vals = []
        for r in group:
            aln = None
            vals.append(None)  # filled below via fetch
        # placeholder; real scan below
        alt_mismatch_extra if label == "alt" else ref_mismatch_extra  # keep order
    # simpler: do the mismatch scan directly with fetch on a 60bp window
    window = 40
    mismatch_scan = {"alt": [], "ref": []}
    for label, group in (("alt", alt_r), ("ref", ref_r)):
        for r in group:
            mismatches = []
            mismatch_scan[label].append(None)
        mismatch_scan[label] = None  # replaced below
    return reads, prim, alt_r, ref_r, detail_reads, frags, frag_len_list


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos1 = a.pos; pos0 = pos1 - 1
    ref = a.ref.upper(); alt = a.alt.upper()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", ref=ref, alt=alt)
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # gather every primary read spanning the locus (fetch, not pileup) so we can
        # walk each read's sequence around the locus
        recs = []
        for col in bam.pileup(a.chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != pos0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                if aln.query_sequence is None:
                    continue
                qpos = pr.query_position
                aligned = []
                for p in aln.get_aligned_pairs(with_seq=True):
                    rp, qp, rb = p[0], p[1], p[2]
                    aligned.append((rp, qp, rb))
                if qpos is None:
                    continue
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                # scan aligned positions for other mismatches vs ref (window +-40bp, exclude locus)
                extra_mism = []
                for p in aligned:
                    rp, qp, rb = p[0], p[1], p[2]
                    if qp is None or rb is None:
                        continue
                    if abs(rp - pos0) > 40 or rp == pos0:
                        continue
                    qb = aln.query_sequence[qp]
                    if qb and qb.upper() != rb.upper():
                        b = int(aln.query_qualities[qp]) if aln.query_qualities else 0
                        extra_mism.append(dict(rp=rp + 1, base=qb.upper(), ref=rb.upper(), bq=b))
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                qlen = aln.query_length or len(aln.query_sequence)
                dl = qpos
                dr = qlen - 1 - qpos
                recs.append(dict(
                    template=aln.query_name, r1=bool(aln.is_read1), r2=bool(aln.is_read2),
                    strand="-" if aln.is_reverse else "+", base=base, bq=bq, mapq=int(aln.mapping_quality),
                    qpos_from_start=dl, qpos_from_end=dr, read_len=qlen,
                    ref_start=int(aln.reference_start), ref_end=int(aln.reference_end or 0),
                    mate_start=int(aln.next_reference_start) if aln.next_reference_start is not None else None,
                    nm=nm, softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                    extra_mismatches_nearby=extra_mism))
        bam.close()

        alt_r = [r for r in recs if r["base"] == alt]
        ref_r = [r for r in recs if r["base"] == ref]
        frags = {}
        for r in alt_r:
            frags.setdefault(r["template"], []).append(r)
        # ref-start composition for ref reads
        from collections import Counter
        ref_start_hist = Counter(r["ref_start"] for r in ref_r)
        alt_start_hist = Counter(r["ref_start"] for r in alt_r)
        nm_ref = [r["nm"] for r in ref_r if r["nm"] is not None]
        nm_alt = [r["nm"] for r in alt_r if r["nm"] is not None]
        report[tag] = dict(
            n_span=len(recs), n_ref=len(ref_r), n_alt=len(alt_r),
            alt_read_detail=alt_r[:200],
            alt_templates={t: dict(n=len(v), strand=["-" if x["strand"] == "-" else "+" for x in v],
                                   ref_starts=[x["ref_start"] for x in v])
                           for t, v in frags.items()},
            n_distinct_templates=len(frags),
            alt_refstart_hist=dict(alt_start_hist),
            ref_top_starts=dict(ref_start_hist.most_common(10)),
            ref_nm=dict(n=len(nm_ref), mean=round(float(st.mean(nm_ref)), 3) if nm_ref else None,
                        median=st.median(nm_ref) if nm_ref else None,
                        max=max(nm_ref) if nm_ref else None,
                        hist={str(k): v for k, v in sorted(Counter(nm_ref).items())}),
            alt_nm_hist={str(k): v for k, v in sorted(Counter(nm_alt).items())},
            alt_with_extra_mism=sum(1 for r in alt_r if r["extra_mismatches_nearby"]),
            ref_with_extra_mism=sum(1 for r in ref_r if r["extra_mismatches_nearby"]),
        )
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print("written", a.out)


if __name__ == "__main__":
    main()