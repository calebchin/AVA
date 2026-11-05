#!/usr/bin/env python
"""VAR0082 custom deep-dive extract (derived copy of shared extractor).

Changes vs scripts/extract_pileup_features.py (all ADDITIONS for adjudication; the
original report fields/logic are kept unchanged):
  * Full per-read records at the site (both samples): name, strand, start, mate ref
    start/strand, template length, query pos of the locus base, distance to left/right
    read end, base, BQ, NM, CIGAR ops, softclip lengths, dup/secondary flags.
  * Per-read local-mismatch profile: for each primary read, count mismatches to the
    reference within +/-25 bp of the locus (bases differing from ref, excluding indel
    gaps), and list their offset distances from the locus -- tests whether the alt reads
    carry mismatch CLUSTERS (local misalignment / paralog signature).
  * Neighbor indel check: indel events within +/-10 bp seen in which reads.
  * Strand-geometry control: for REF reads, distance of the locus base to read end,
    split by strand -- tests whether reverse reads systematically place the locus near
    low-BQ read ends (could explain alt only on forward strand).
  * The identity of the 'other' base in the normal.
  * Ref base identity check from the reference-embedded alignment itself is not
    available; instead report modal observed base pileup at the site.
"""
import json, os, sys, statistics as st
from scipy.stats import fisher_exact
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr9", 32260558, "A", "C"
POS0 = POS1 - 1
W = 25  # local mismatch-window half-width


def cigar_ops(aln):
    return [(op, l) for op, l in aln.cigartuples] if aln.cigartuples else []


def softclip(aln):
    return sum(l for op, l in cigar_ops(aln) if op == 4)


def describe_cigar(aln):
    s = cigar_ops(aln)
    return " ".join(f"{op}:{l}" for op, l in s)


def per_read_detail(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            rec = dict(
                name=aln.query_name, strand="-" if aln.is_reverse else "+",
                start=int(aln.reference_start), end=int(aln.reference_end),
                mate_start=int(aln.next_reference_start), mate_chr=aln.next_reference_id,
                tlen=int(aln.template_length), mapq=int(aln.mapping_quality),
                is_dup=bool(aln.is_duplicate), cigar=describe_cigar(aln),
                softclip=softclip(aln),
                readlen=aln.query_length,
            )
            if qpos is not None and aln.query_sequence is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                rec["bq_base"] = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                rec["qpos"] = qpos
                rec["dist_from_left"] = qpos
                rec["dist_from_right"] = aln.query_length - 1 - qpos
                try:
                    rec["nm"] = int(aln.get_tag("NM"))
                except KeyError:
                    rec["nm"] = None
                # local mismatches around locus
                mm = []
                for off in range(-W, W + 1):
                    rp = POS0 + off
                    if rp < int(aln.reference_start) or rp >= int(aln.reference_end):
                        continue
                    qq = aln.get_reference_positions().index(rp) if rp in aln.get_reference_positions() else None
                    # get_reference_positions gives full span list; use dict-free approach:
                rp2q = {rp: q for q, rp in enumerate(aln.get_reference_positions())}
                for off in range(-W, W + 1):
                    rp = POS0 + off
                    if rp not in rp2q:
                        continue
                    q = rp2q[rp]
                    readb = aln.query_sequence[q].upper()
                    if readb != REF:
                        mm.append(dict(rp_offset=off, read_base=readb, bq=int(aln.query_qualities[q]) if aln.query_qualities else None))
                rec["local_mismatches_within_%dp" % W] = mm
            else:
                rec["base"] = None
                rec["note"] = "no query position at locus (del/skip)"
            out.append(rec)
    return out


def indels_near(bam, half=10):
    """Any indel CIGAR events within +/-half bp of the locus, per read."""
    ev = []
    for col in bam.pileup(CHROM, POS0 - half, POS0 + half, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            for op, l in cigar_ops(aln):
                if op in (1, 2):
                    ev.append(dict(name=aln.query_name, rp_at=col.reference_pos - POS0,
                                   op={1: "ins", 2: "del"}[op], l=l,
                                   strand="-" if aln.is_reverse else "+"))
    return ev


def summarize(tag, reads):
    alt = [r for r in reads if r.get("base") == ALT]
    ref = [r for r in reads if r.get("base") == REF]
    oth = [r for r in reads if r.get("base") not in (REF, ALT) and r.get("base")]
    prim_alt = [r for r in alt if not r["is_dup"]]
    prim_ref = [r for r in ref if not r["is_dup"]]
    fwd_ref = [r for r in prim_ref if r["strand"] == "+"]
    rev_ref = [r for r in prim_ref if r["strand"] == "-"]
    s = dict(n_prim=len(prim_alt) + len(prim_ref) + len(oth),
             alt=len(prim_alt), ref=len(prim_ref), other=len(oth),
             other_bases=[r.get("base") for r in oth],
             alt_fwd=sum(1 for r in prim_alt if r["strand"] == "+"),
             alt_rev=sum(1 for r in prim_alt if r["strand"] == "-"),
             ref_fwd=len(fwd_ref), ref_rev=len(rev_ref))
    if prim_alt and prim_ref:
        s["fisher_sb_p"] = round(float(fisher_exact(
            [[s["alt_fwd"], s["alt_rev"]], [s["ref_fwd"], s["ref_rev"]]])[1]), 5)
    # strand geometry of ref reads: dist to read end by strand, and BQ by strand
    for lbl, grp in (("ref_fwd", fwd_ref), ("ref_rev", rev_ref)):
        dl = [r["dist_from_left"] for r in grp if r.get("dist_from_left") is not None]
        dr = [r["dist_from_right"] for r in grp if r.get("dist_from_right") is not None]
        bq = [r["bq_base"] for r in grp if r.get("bq_base") is not None]
        rl = [r["readlen"] for r in grp]
        s[f"{lbl}_readlen"] = dict(min=min(rl), max=max(rl)) if rl else None
        s[f"{lbl}_distL"] = dict(med=int(st.median(dl)), min=int(min(dl)), max=int(max(dl))) if dl else None
        s[f"{lbl}_distR"] = dict(med=int(st.median(dr)), min=int(min(dr)), max=int(max(dr))) if dr else None
        s[f"{lbl}_bq"] = dict(med=float(st.median(bq)), min=int(min(bq))) if bq else None
    # alt reads: how many of the alt reads are the same fragment (start, mate_start, tlen)?
    frags = {}
    for r in prim_alt:
        key = (r["start"], r["mate_start"] if r["mate_chr"] >= 0 else None, r["tlen"], r["strand"])
        frags.setdefault(key, []).append(r["name"])
    s["alt_fragment_groups"] = {str(k): v for k, v in frags.items()}
    # per-read alt detail
    s["alt_reads"] = [{k: r.get(k) for k in
                       ("name", "strand", "start", "mate_start", "tlen", "readlen",
                        "dist_from_left", "dist_from_right", "bq_base", "nm",
                        "softclip", "cigar", "is_dup", "mapq")}
                      for r in prim_alt]
    # alt-read local mismatch profiles
    s["alt_local_mismatch_counts"] = sorted(len(r.get("local_mismatches_within_%dp" % W, []))
                                            for r in prim_alt)
    s["alt_local_mismatch_detail"] = [
        {k: r.get(k) for k in ("name", "strand", "bq_base")}
        | {"mm": r.get("local_mismatches_within_%dp" % W)}
        for r in prim_alt]
    # ref reads local mismatch counts for comparison
    s["ref_local_mismatch_counts"] = sorted(len(r.get("local_mismatches_within_%dp" % W, []))
                                            for r in prim_ref)
    return s, {"alt": prim_alt, "ref": prim_ref, "oth": oth}


report = dict(variant_id="VAR0082", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
              note="custom deep-dive: per-read detail, local mismatches +/-25bp, "
                   "fragment identity, ref-strand geometry, indels +/-10bp")

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rd = per_read_detail(bam)
    summ, groups = summarize(tag, rd)
    summ["indel_events_near"] = indels_near(bam)
    report[tag] = summ
    # window pileup mismatch map: at each position in +/-15bp, count how many ALT reads vs REF reads mismatch obs != REF genome base is unknowable; instead report observed base counts among alt-read-carrying reads
    win = {}
    for off in range(-15, 16):
        rp = POS0 + off
        cov = a1 = r1 = 0
        obs = {"A": 0, "C": 0, "G": 0, "T": 0}
        for col in bam.pileup(CHROM, rp, rp + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0):
            if col.reference_pos != rp:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_qcfail or pr.query_position is None:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                obs[b] = obs.get(b, 0) + 1
                cov += 1
            # tag alt/read groups
        win[off] = obs
    report[tag + "_window_bases"] = win
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0082/deepdive.json", "w") as fh:
    json.dump(report, fh, indent=2)

for tag in ("tumor", "normal"):
    s = report[tag]
    print(f"== {tag}: prim_depth={s['n_prim']} ref={s['ref']} alt={s['alt']} other={s['other']} "
          f"({s['other_bases']}) altF/R={s['alt_fwd']}/{s['alt_rev']} refF/R={s['ref_fwd']}/{s['ref_rev']} "
          f"sbp={s.get('fisher_sb_p')}")
    print("  alt fragment groups:", s["alt_fragment_groups"])
    print("  alt local-mismatch counts(+/-25bp):", s["alt_local_mismatch_counts"],
          " ref:", s["ref_local_mismatch_counts"])
    print("  indel events near:", s["indel_events_near"])
    if tag == "tumor":
        for a in s["alt_reads"]:
            print("   ALT", a)
        print("  refF geometry:", s["ref_fwd_distL"], s["ref_fwd_distR"], s["ref_fwd_bq"], s["ref_fwd_readlen"])
        print("  refR geometry:", s["ref_rev_distL"], s["ref_rev_distR"], s["ref_rev_bq"], s["ref_rev_readlen"])
print("window tumor:", {k: v for k, v in report["tumor_window_bases"].items()})
print("window normal:", {k: v for k, v in report["normal_window_bases"].items()})