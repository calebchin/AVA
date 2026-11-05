#!/usr/bin/env python
"""VAR0149 custom extension of extract_pileup_features.py (my own copy).

Base copy: variant_review_poc/scripts/extract_pileup_features.py (unmodified run
already saved to evidence.json). This copy ADDS the following features I judged
relevant for a very-low-alt-support call:
  - ref-read NM tag distribution (is the alt reads' NM=1 just the variant itself?)
  - local-context window +/-10bp: per-base non-ref counts in tumor+normal
    (clustered mismatches would smell like mismapping/oxidation artifacts)
  - alt-read detail: full CIGAR (indels near site), query offset fraction along
    read, mean per-base BQ over the aligned part, insert size, mate chrom/pos
    (mate-overlap can inflate low-VAF support)
  - alt reads' overlapping-pair check at the site
Run output: VAR0149_ext.json (separate file; original evidence.json left as-is).
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)


def softclip_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4)


def indels_near(a, pos0, span=10):
    out = []
    rp = a.reference_start
    for op, l in (a.cigartuples or []):
        if op in (0, 7, 8):
            rp += l
        elif op in (1,):
            if abs(rp - pos0) <= span:
                out.append(("I", rp, l))
            rp0 = rp  # insertion consumes no ref
        elif op in (2,):
            if abs(rp - pos0) <= span:
                out.append(("D", rp, l))
            rp += l
        elif op in (4,):
            pass
        elif op in (5,):
            pass
        else:
            pass
    return out


def read_block(a, pos0):
    """Per-read info: mismatches vs ref positions list, mean BQ, offset frac."""
    q = a.query_sequence
    qual = a.query_qualities or []
    nm = None
    try:
        nm = int(a.get_tag("NM"))
    except KeyError:
        pass
    alen = a.query_alignment_length or 1
    qual = list(a.query_qualities or [])
    seg = qual[a.query_alignment_start: a.query_alignment_end or len(qual)] if qual else []
    return dict(
        mapq=int(a.mapping_quality), is_rev=bool(a.is_reverse), nm=nm,
        softclip=softclip_len(a),
        cigar=[(op, l) for op, l in (a.cigartuples or [])],
        aln_frac=None,
        mean_bq_aln=round(st.mean(seg), 1) if seg else None,
        insert=int(abs(a.template_length or 0)),
        mate=(a.next_reference_name or str(a.next_reference_id), int(a.next_reference_start or -1))
            if a.is_paired else None,
        proper=bool(a.is_proper_pair), ref_start=int(a.reference_start),
        indels_near=indels_near(a, pos0),
    )


def window_profile(bam, chrom, pos1, ref, alt, half=10):
    """Per-position non-ref counts in [pos-half, pos+half] for primary non-dup reads."""
    pos0 = pos1 - 1
    rows = {}
    for col in bam.pileup(chrom, pos0 - half, pos0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if p is None or not (pos0 - half <= p <= pos0 + half):
            continue
        counts = {}
        depth = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                depth += 1  # del/skip
                counts["DEL"] = counts.get("DEL", 0) + 1
                continue
            b = a.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
            depth += 1
        rows[p + 1] = dict(depth=depth, counts=counts)
    return rows


def profile(bam, chrom, pos1, ref, alt, half=10):
    pos0 = pos1 - 1
    ref_r, alt_r, oth_r, other_list = [], [], [], []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            info = read_block(a, pos0)
            qlen = a.query_alignment_length
            info["aln_frac"] = round(q / max(qlen - 1, 1), 3)
            if info["mean_bq_aln"] is None and a.query_alignment_end is not None:
                pass  # mean_bq_aln computed in read_block
            info["base"], info["bq"] = b, int(a.query_qualities[q]) if a.query_qualities else None
            if b == ref:
                ref_r.append(info)
            elif b == alt:
                alt_r.append(info)
            else:
                oth_r.append(info)
    ref_nm = sorted(r["nm"] for r in ref_r if r["nm"] is not None)
    out = dict(
        depth=len(ref_r) + len(alt_r) + len(oth_r),
        ref_n=len(ref_r), alt_n=len(alt_r), other_n=len(oth_r),
        ref_nm_dist={str(k): v for k, v in sorted(
            {x: ref_nm.count(x) for x in set(ref_nm)}.items())},
        ref_nm_mean=round(st.mean(ref_nm), 3) if ref_nm else None,
        alt_read_detail=[{k: r[k] for k in
                          ("base", "bq", "mapq", "is_rev", "nm", "softclip", "aln_frac",
                           "mean_bq_aln", "insert", "mate", "proper", "ref_start",
                           "indels_near")} for r in alt_r],
        window={str(p): w for p, w in window_profile(bam, chrom, pos1, ref, alt, half).items()},
    )
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", default="chr1")
    ap.add_argument("--pos", type=int, default=201176477)
    ap.add_argument("--ref", default="T")
    ap.add_argument("--alt", default="G")
    ap.add_argument("--out", default=os.path.join(BASE, "VAR0149_ext.json"))
    a = ap.parse_args()
    rep = dict(variant_id="VAR0149", note="custom extended features; no verdict")
    bt = bam_access.open_tumor()
    rep["tumor"] = profile(bt, a.chrom, a.pos, a.ref.upper(), a.alt.upper())
    bt.close()
    bn = bam_access.open_normal()
    rep["normal"] = profile(bn, a.chrom, a.pos, a.ref.upper(), a.alt.upper())
    bn.close()
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    print(json.dumps({k: v for k, v in rep.items() if k in ("tumor", "normal")},
                     indent=1)[:6000])


if __name__ == "__main__":
    main()