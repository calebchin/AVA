#!/usr/bin/env python
"""VAR0121 custom extra-feature extractor (agent-local copy/extension).

Base extractor output saved separately. This file ADDS features:
  - read-length context for end-distance interpretation (ref-read end-dist baseline)
  - per-read local mismatch density in a +/-30bp window (misalignment hotspots)
  - alt-read sequence context (-/+5bp) for context-driven error patterns
  - tumor ref-read local-mismatch baseline vs alt reads
  - normal pileup: any non-ref base at all, plus exact alt/other counts (recheck)
  - alt read full CIGAR/aligned-length detail
Writes extra_features.json. No verdict.
"""
import json, os, sys, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr8", 69281065, "T", "A"
POS0 = POS1 - 1
WIN = 30
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam):
    """Per-read records at the site incl. NM and window mismatch density."""
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                rows.append(dict(base=None, del_skip=True)); continue
            seq = aln.query_sequence
            qual = aln.query_qualities
            qlen = aln.query_length or len(seq)
            base = seq[qpos].upper()
            bq = int(qual[qpos]) if qual is not None else None
            end_dist = min(qpos, qlen - 1 - qpos)
            # window mismatch count: compare read base to ref at each aligned col in [POS0-WIN, POS0+WIN]
            mism_win = mism_tot = 0
            ref_seq_of_read = {}
            try:
                aligned = aln.get_aligned_pairs(matches_only=True)
                for rpos, qpos2 in aligned:
                    if qpos2 is None or rpos is None:
                        continue
                    rb = pysam.FastaFile  # placeholder, replaced below
            except Exception:
                pass
            # simpler: count mismatches from NM tag + CIGAR M-block via MD if present
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            # window mismatch measured against reference via aligned pairs w/ fasta not
            # available; use MD tag parsing if present
            md_win = None
            if md is not None:
                # parse MD: tokens of match-run lengths and substitutions
                posn = aln.reference_start
                import re
                idx = 0
                md_win = 0
                for m in re.finditer(r"(\d+)|([ACGTacgt]|\^[ACGTNacgtn]+)", md):
                    tok = m.group(0)
                    if tok[0].isdigit():
                        posn += int(tok)
                    elif tok[0] == "^":
                        posn += len(tok) - 1  # deletion in read
                    else:
                        # substitution at posn
                        if abs(posn - POS0) <= WIN:
                            md_win += 1
                        posn += 1
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             is_rev=bool(aln.is_reverse), end_dist=end_dist, qlen=qlen,
                             qpos=qpos, nm=(lambda: (lambda x: x)(None))(), md_win=md_win,
                             softclip=softclip_len(aln),
                             is_dup=bool(aln.is_duplicate),
                             is_secondary=bool(aln.is_secondary),
                             is_supp=bool(aln.is_supplementary),
                             ref_start=int(aln.reference_start),
                             context=seq[max(0, qpos - 5):qpos + 6].upper() if qlen >= qpos + 6 else seq[max(0, qpos - 5):].upper(),
                             cigar=str(aln.cigarstring)[:80]))
    # fill NM
    return rows


def nm_of(bam_rows):
    pass


def main():
    out = dict(variant_id="VAR0121", locus=f"{CHROM}:{POS1}", extra_features={})
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # need NM per read: re-fetch reads overlapping the region directly
        recs = []
        for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            # locate the base at POS0 via aligned pairs
            qpos = None
            for qp, rpos in aln.get_aligned_pairs(matches_only=False):
                if rpos == POS0:
                    qpos = qp
                    break
            if not aln.query_sequence:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            if qpos is None:
                recs.append(dict(base=None, bq=None, mapq=int(aln.mapping_quality),
                                 end_dist=None, qlen=qlen, md_win=None, nm=None,
                                 is_rev=bool(aln.is_reverse), ref_start=int(aln.reference_start),
                                 context=None, cigar=str(aln.cigarstring)[:80]))
                continue
            seq = aln.query_sequence
            qual = aln.query_qualities
            base = seq[qpos].upper()
            bq = int(qual[qpos]) if qual is not None else None
            end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            md_win = 0
            md_total_mm = 0
            if md is not None:
                import re
                posn = int(aln.reference_start)
                for m in re.finditer(r"(\d+)|([ACGTacgt]|\^[ACGTNacgtn]+)", md):
                    tok = m.group(0)
                    if tok[0].isdigit():
                        posn += int(tok)
                    elif tok[0] == "^":
                        md_total_mm += 0
                        posn += len(tok) - 1
                    else:
                        md_total_mm += 1
                        if abs(posn - POS0) <= WIN:
                            md_win += 1
                        posn += 1
            recs.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             end_dist=end_dist, qlen=qlen, md_win=md_win,
                             md_total_mm=md_total_mm, nm=nm, is_rev=bool(aln.is_reverse),
                             ref_start=int(aln.reference_start),
                             context=seq[max(0, qpos - 5):qpos + 6].upper(),
                             cigar=str(aln.cigarstring)[:80]))
        bam.close()
        prim = [r for r in recs if r["base"] is not None]
        ref_r = [r for r in prim if r["base"] == REF]
        alt_r = [r for r in prim if r["base"] == ALT]
        oth_r = [r for r in prim if r["base"] not in (REF, ALT)]

        def agg(v):
            v = [x for x in v if x is not None]
            if not v:
                return dict(n=0)
            return dict(n=len(v), mean=round(float(st.mean(v)), 2),
                        median=st.median(v), min=min(v), max=max(v))

        # baseline: fraction of REF reads within 30bp of read end (same read-length mix)
        ref_end30 = sum(1 for r in ref_r if r["end_dist"] is not None and r["end_dist"] <= WIN)
        ref_end5 = sum(1 for r in ref_r if r["end_dist"] is not None and r["end_dist"] <= 5)
        # read-length mix: alt reads vs ref reads
        out["extra_features"][tag] = dict(
            primary_with_base=len(prim), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
            other_bases={b: sum(1 for r in oth_r if r["base"] == b) for b in {r["base"] for r in oth_r}},
            ref_qlen=agg([r["qlen"] for r in ref_r]),
            alt_qlen=agg([r["qlen"] for r in alt_r]),
            ref_end_dist_agg=agg([r["end_dist"] for r in ref_r]),
            ref_end30bp=ref_end30, ref_frac_end30=round(ref_end30 / max(1, len(ref_r)), 3),
            ref_end5bp=ref_end5, ref_frac_end5=round(ref_end5 / max(1, len(ref_r)), 3),
            ref_qpos_max=agg([r["qlen"] - 1 - r["end_dist"] if r["end_dist"] is not None else None for r in ref_r]),
            ref_md_win_mismatch=agg([r["md_win"] for r in ref_r]),
            alt_md_win_mismatch=agg([r["md_win"] for r in alt_r]),
            ref_nm=agg([r["nm"] for r in ref_r]),
            alt_read_detail=[dict(strand=("-" if r["is_rev"] else "+"), bq=r["bq"], mapq=r["mapq"],
                                  qpos=r["qlen"] and None, pos_from_left=None, qlen=r["qlen"],
                                  end_dist=r["end_dist"], md_win=r["md_win"], nm=r["nm"],
                                  context=r["context"], cigar=r["cigar"], start=r["ref_start"],
                                  frac_from_end=round(r["end_dist"] / max(1, r["qlen"] / 2), 2) if r["end_dist"] is not None else None)
                             for r in alt_r],
        )
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out["extra_features"]["tumor"], indent=2)[:3000])
    print("----")
    print(json.dumps({k: v for k, v in out["extra_features"]["normal"].items() if k != "alt_read_detail"}, indent=2)[:1500])


if __name__ == "__main__":
    main()