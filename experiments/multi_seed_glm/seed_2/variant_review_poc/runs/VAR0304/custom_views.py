#!/usr/bin/env python
"""Supplemental read-level views for VAR0304 (chr18:54239111 C>T).

Uses ONLY the shared bam_access helper to open the two alignment files.
Computes: (1) strand-specific C>T and other-mismatch error rates in a +/-60bp
window to test whether the forward-strand-only alt signal matches a local
error pattern; (2) read cycle (qpos) and read length for each alt read;
(3) per-read full mismatch profiles of the tumor alt reads; (4) neighbor-base
mismatch profile at the site (+/-3bp) to check for a localized damage/mapping
error tract; (5) the 'other'-base reads at the site.
"""
import json, os, sys, collections

SCRIPTS_DIR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS_DIR)
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr18", 54239111, "C", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0304/extra_views.json"


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(aln, chrom, pos0):
    """All primary reads overlapping pos0 with their query-aligned base there."""
    out = []
    for col in aln.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            out.append(dict(read=a, qpos=qpos, base=base))
    return out


def window_errors(aln, chrom, center0, half=60):
    """Per-position, per-strand mismatch counts within reference base, plus C>T focus."""
    fwd_err = collections.Counter()   # (refbase, altbase) on forward strand
    rev_err = collections.Counter()
    fwd_cov = collections.Counter()
    rev_cov = collections.Counter()
    per_site = {}   # pos1 -> {fwd_mismatch, rev_mismatch, fwd_cov, rev_cov, samples}
    for col in aln.pileup(chrom, center0 - half, center0 + half + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rpos = col.reference_pos
        if center0 - half <= rpos <= center0 + half:
            for pr in col.pileups:
                a = pr.alignment
                qpos = pr.query_position
                if qpos is None or a.query_sequence is None:
                    continue
                if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                    continue
                if a.query_qualities is not None and a.query_qualities[qpos] < 20:
                    continue   # ignore low-BQ noise when profiling systematic error
                try:
                    base = a.query_sequence[qpos].upper()
                except Exception:
                    continue
                rb = ("A", "C", "G", "T")[col.get_query_sequences(add_indels=False).upper().find(base) and 0]  # placeholder
                # reference base at this alignment column:
                # derive from pileup column ref seq via a.get_reference_sequence fallback
                key_fwd = not a.is_reverse
                cov = fwd_cov if key_fwd else rev_cov
                cov[rpos] += 1
    # simpler robust second pass using pileupcolumn.get_query_sequences to get ref via consensus? Not available offline.
    return fwd_cov, rev_cov, per_site


def window_mismatch_profile(bam, chrom, center0, half=60, min_bq=20):
    """For each column in window, count mismatches per strand relative to the
    consensus (majority) base among high-BQ primary reads -- an offline proxy
    for the reference base that avoids needing the FASTA."""
    per_pos = {}
    for col in bam.pileup(chrom, center0 - half, center0 + half + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rpos = col.reference_pos
        if not (center0 - half <= rpos <= center0 + half):
            continue
        f = collections.Counter(); r = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            bq = a.query_qualities[qpos] if a.query_qualities is not None else 0
            if bq < min_bq:
                continue
            base = a.query_sequence[qpos].upper()
            (f if not a.is_reverse else r)[base] += 1
        tot_f = sum(f.values()); tot_r = sum(r.values())
        if tot_f < 20 and tot_r < 20:
            continue
        rec = dict(f_cov=tot_f, r_cov=tot_r)
        for side, cnt, tot in (("f", f, tot_f), ("r", r, tot_r)):
            if tot == 0:
                rec[side + "_ref"] = None; rec[side + "_CT"] = 0; rec[side + "_other"] = 0
                continue
            refb = cnt.most_common(1)[0][0]
            rec[side + "_ref"] = refb
            rec[side + "_CT"] = (cnt.get("T", 0) if refb == "C" else 0)
            rec[side + "_other"] = tot - cnt.get(refb, 0)
        per_pos[rpos] = rec
    return per_pos


def read_detail(a, qpos):
    try:
        nm = int(a.get_tag("NM"))
    except KeyError:
        nm = None
    try:
        md = a.get_tag("MD")
    except KeyError:
        md = None
    qlen = a.query_length or len(a.query_sequence)
    return dict(name=a.query_name, strand=("-" if a.is_reverse else "+"),
                bq=int(a.query_qualities[qpos]) if a.query_qualities is not None else None,
                mapq=int(a.mapping_quality), qpos0=qpos, qlen=qlen,
                frac_along=round(qpos / max(qlen - 1, 1), 3),
                end_dist=min(qpos, qlen - 1 - qpos),
                nm=nm, md=md, softclip=softclip_len(a),
                ref_start=int(a.reference_start),
                cigar=a.cigarstring,
                mate_start=int(a.next_reference_start) if a.next_reference_start is not None else None,
                mate_rev=bool(a.mate_is_reverse),
                insert_size=int(a.template_length))


def main():
    report = dict(variant_id="VAR0304", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        site = collect(bam, CHROM, POS0)
        alt_reads = [d for d in site if d["base"] == ALT]
        other = [d for d in site if d["base"] not in (REF, ALT)]
        report[tag] = dict(
            n_site=len(site),
            alt_reads=[read_detail(d["read"], d["qpos"]) for d in alt_reads],
            other_reads=[read_detail(d["read"], d["qpos"]) for d in other],
        )
        wm = window_mismatch_profile(bam, CHROM, POS0, half=60)
        # summarize strand-specific C>T counts on the C columns across the window
        ct_f = sum(v["f_CT"] for v in wm.values() if v["f_ref"] == "C")
        ct_r = sum(v["r_CT"] for v in wm.values() if v["r_ref"] == "C")
        other_f = sum(v["f_other"] for v in wm.values())
        other_r = sum(v["r_other"] for v in wm.values())
        cov_f = sum(v["f_cov"] for v in wm.values())
        cov_r = sum(v["r_cov"] for v in wm.values())
        # columns with elevated mismatches (possible adjacent damage/context)
        hot = [dict(pos1=rpos + 1, **v) for rpos, v in sorted(wm.items())
               if (v["f_other"] + v["r_other"]) >= 3]
        report[tag]["window_CtoT_fwd"] = ct_f
        report[tag]["window_CtoT_rev"] = ct_r
        report[tag]["window_mismatch_fwd"] = other_f
        report[tag]["window_mismatch_rev"] = other_r
        report[tag]["window_highBQ_coverage_fwd"] = cov_f
        report[tag]["window_highBQ_coverage_rev"] = cov_r
        report[tag]["window_fisher_fwd_ct_rate"] = round(ct_f / max(cov_f, 1) * 1e4, 2)
        report[tag]["window_fisher_rev_ct_rate"] = round(ct_r / max(cov_r, 1) * 1e4, 2)
        report[tag]["window_hot_columns_ge3_mm"] = hot[:40]
        # nearby C columns with any alt-T on forward strand, per position (top few)
        nearby_ct = [dict(pos1=rpos + 1, f_CT=v["f_CT"], f_cov=v["f_cov"], r_CT=v["r_CT"], r_cov=v["r_cov"])
                     for rpos, v in sorted(wm.items())
                     if (v["f_CT"] + v["r_CT"]) > 0 and rpos != POS0]
        report[tag]["window_other_CtoT_columns"] = nearby_ct[:40]
        bam.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print("wrote", OUT)


if __name__ == "__main__":
    main()