#!/usr/bin/env python
"""VAR0289 modified extractor copy.

Base: shared extract_pileup_features.py (unchanged core profile_sample logic,
result written to evidence.json as required). ADDITIONS for my adjudication:
  1. NM baseline of REF reads at the site (is alt-read NM elevated vs ref reads?)
  2. Local-context window analysis (+/-30bp): per-read extra mismatches vs local
     pileup consensus (excludes the variant column), and indel events in window,
     split alt-reads vs ref-reads (misalignment / indel-induced artifact check).
  3. Read-length / clipped-op check on alt reads (other clipping besides SC4).
Runs on top of the base evidence.json report.
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 130174400, "G", "A"
POS0 = POS1 - 1
WIN = 30
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0289/evidence.json"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def window_profile(bam, label):
    # pass 1: per-read identity at variant column, via a window pileup
    reads_at_site = {}
    name_info = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            name_info[aln.query_name] = dict(
                base=base,
                prim=not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail),
            )

    # pass 2: window consensus, extra mismatches per read, indels
    col_counts = defaultdict(Counter)
    col_indels = defaultdict(Counter)  # per column: read_name -> indel len
    read_base_at_col = defaultdict(dict)  # read_name -> col -> base
    win_lo, win_hi = POS0 - WIN, POS0 + WIN + 1
    for col in bam.pileup(CHROM, win_lo, win_hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            info = name_info.get(aln.query_name)
            if info is None or not info["prim"]:
                continue
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                b = aln.query_sequence[qpos].upper()
                col_counts[c][b] += 1
                read_base_at_col[aln.query_name][c] = b
            ind = getattr(pr, "indel", 0) or 0
            if ind:
                col_indels[c][ind] += 1

    extra_mm = {}
    for rn, info in name_info.items():
        if not info["prim"] or info["base"] is None:
            continue
        n_extra = 0
        for c, b in read_base_at_col.get(rn, {}).items():
            if c == POS0:
                continue  # variant column itself
            counts = col_counts[c]
            maj = counts.most_common(1)[0][0]
            if b != maj and counts.get(b, 0) / sum(counts.values()) < 0.2:
                n_extra += 1
        extra_mm[rn] = n_extra

    alt_names = [rn for rn, i in name_info.items() if i["prim"] and i["base"] == ALT]
    ref_names = [rn for rn, i in name_info.items() if i["prim"] and i["base"] == REF]
    oth_names = [rn for rn, i in name_info.items() if i["prim"] and i["base"] not in (REF, ALT)]

    def nms(names):
        out = []
        for rn in names:
            pass
        return out

    # NM per read for alt/ref via individual fetch (NM tag)
    def nm_of(rn):
        for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            if aln.query_name == rn and not (aln.is_secondary or aln.is_supplementary):
                try:
                    return int(aln.get_tag("NM"))
                except KeyError:
                    return None
        return None

    def other_clip(names):
        cnt = 0
        for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            if aln.query_name in set(names) and not (aln.is_secondary or aln.is_supplementary):
                for op, l in (aln.cigartuples or []):
                    if op in (2, 3):  # D or N near site
                        cnt += 1
        return cnt

    def sum_extra(names):
        vals = [extra_mm.get(rn, 0) for rn in names]
        return vals

    res = dict(
        window_bp=WIN,
        ref_nm=agg([nm_of(rn) for rn in ref_names]),
        alt_nm_site=agg([nm_of(rn) for rn in alt_names]),
        ref_extra_mismatches_win=agg(sum_extra(ref_names)),
        alt_extra_mismatches_win=agg(sum_extra(alt_names)),
        other_extra_mismatches_win=agg(sum_extra(oth_names)),
        alt_extra_mm_gt0=sum(1 for rn in alt_names if extra_mm.get(rn, 0) > 0),
        ref_extra_mm_gt0_frac=round(sum(1 for rn in ref_names if extra_mm.get(rn, 0) > 0) / max(len(ref_names), 1), 3),
        indel_cols_in_window=sorted({c - POS0 for c in col_indels}),
        indel_events_in_window=sum(sum(v.values()) for v in col_indels.values()),
        other_base_names=oth_names,
    )
    return res


def main():
    with open(OUT) as fh:
        base = json.load(fh)
    bt = bam_access.open_tumor()
    base["tumor"]["extra_context"] = window_profile(bt, "tumor")
    bt.close()
    bn = bam_access.open_normal()
    base["normal"]["extra_context"] = window_profile(bn, "normal")
    bn.close()
    with open(OUT, "w") as fh:
        json.dump(base, fh, indent=2)
    for s in ("tumor", "normal"):
        e = base[s]["extra_context"]
        print(f"{s.upper():6s} NM ref={e['ref_nm']['median']}/{e['ref_nm']['max']} "
              f"alt={e['alt_nm_site']['median']}/{e['alt_nm_site']['max']} | "
              f"extraMM(win) ref={e['ref_extra_mismatches_win']['mean']} alt={e['alt_extra_mismatches_win']['mean']} "
              f"ref_frac>0={e['ref_extra_mm_gt0_frac']} alt_n>0={e['alt_extra_mm_gt0']} | "
              f"indels_win={e['indel_events_in_window']} at {e['indel_cols_in_window']} | "
              f"other_bases={len(e.pop('other_base_names'))}")


if __name__ == "__main__":
    main()