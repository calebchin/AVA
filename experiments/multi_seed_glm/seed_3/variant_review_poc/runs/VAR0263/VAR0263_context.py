#!/usr/bin/env python
"""Custom context features for VAR0263 chr14:90695175 T>G (blind, read-level only).

Built as a modified companion to the shared extractor (my workdir copy). Uses fetch()
+ get_reference_positions() instead of pileup for robustness, computing:
  * end_dist / start-span / strand split for REF reads (contextualizes alt near-end stats)
  * per-alt-read detail (qpos fraction, which end, NM)
  * +/-30bp window: columns where a minority-base count >= 3 (neighbor variant context)
"""
import sys, json, statistics

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access  # noqa: E402

CHROM, POS, REF, ALT = "chr14", 90695175, "T", "G"
POS0 = POS - 1
LO, HI = POS0 - 40, POS0 + 41


def read_at(bam, pos0):
    ref_d, alt_d, oth_d = [], [], []
    for aln in bam.fetch(CHROM, pos0, pos0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        seq = aln.query_sequence
        qi = None
        for q, r in aln.get_aligned_pairs():
            if r == pos0:
                qi = q
                break
        if qi is None:
            continue
        base = seq[qi].upper()
        bq = int(aln.query_qualities[qi]) if aln.query_qualities else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        rec = dict(rev=bool(aln.is_reverse), mq=int(aln.mapping_quality),
                   start=int(aln.reference_start), tend=int(aln.reference_end or 0),
                   qlen=len(seq), qi=qi, bq=bq, nm=nm)
        rec["qpos_frac"] = round(rec["qi"] / (rec["qlen"] - 1), 2) if rec["qlen"] > 1 else None
        rec["end_dist"] = min(rec["qi"], rec["qlen"] - 1 - rec["qi"])
        (ref_d if base == REF else alt_d if base == ALT else oth_d).append(rec)
    return ref_d, alt_d, oth_d


def window_minority(bam):
    """Count columns in +/-30bp window where a minority base has count >=3."""
    hits = {}
    # gather per-read bases across window once
    cols = {}
    for aln in bam.fetch(CHROM, LO, HI):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        seq = aln.query_sequence
        for r, q in zip(*aln.get_reference_positions(full_length=True)):
            if lo_r := None:
                pass
        # cheap path: iterate positions directly
    return hits


def window_minority2(bam):
    hits = {}
    for aln in bam.fetch(CHROM, LO, HI):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        seq = aln.query_sequence
        ql = aln.query_qualities
        for q, r in aln.get_aligned_pairs():
            if r is None or q is None:
                continue
            off = r - POS0
            if abs(off) > 30:
                continue
            b = seq[q].upper()
            if ql and ql[q] < 20:
                continue
            d = hits.setdefault(off, {})
            d[b] = d.get(b, 0) + 1
    out = {}
    for off, d in sorted(hits.items()):
        tot = sum(d.values())
        best_b, best_n = max(d.items(), key=lambda kv: kv[1])
        for b, n in d.items():
            if b != best_b and n >= 3:
                out.setdefault(off, {})[b] = n
        # record dominant for context on first run
    dominant = {off: max(d.items(), key=lambda kv: kv[1])[0] for off, d in sorted(hits.items())}
    return out, dominant


def main():
    out = {}
    for tag, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
        ref_d, alt_d, oth_d = read_at(bam, POS0)

        def estats(rs):
            ds = sorted(r["end_dist"] for r in rs)
            return None if not ds else dict(n=len(ds), min=ds[0], med=ds[len(ds)//2], max=ds[-1],
                                            frac_le25=round(sum(1 for x in ds if x <= 25)/len(ds), 3))

        at = {}
        at["ref_end_dist"] = estats(ref_d)
        at["alt_end_dist"] = estats(alt_d)
        at["ref_start_span"] = [min(r["start"] for r in ref_d), max(r["start"] for r in ref_d)] if ref_d else None
        at["alt_start_span"] = [min(r["start"] for r in alt_d), max(r["start"] for r in alt_d)] if alt_d else None
        at["ref_tend_span"] = [min(r["tend"] for r in ref_d), max(r["tend"] for r in ref_d)] if ref_d else None
        at["alt_tend_span"] = [min(r["tend"] for r in alt_d), max(r["tend"] for r in alt_d)] if alt_d else None
        at["read_lengths"] = dict(alt=sorted({r["qlen"] for r in alt_d}), ref=sorted({r["qlen"] for r in ref_d}))
        at["alt_qpos_frac"] = [r["qpos_frac"] for r in alt_d]
        at["alt_qsides"] = ["5p" if r["qpos_frac"] < 0.5 else "3p" for r in alt_d]
        at["ref_qpos_frac_med"] = round(statistics.median([r["qpos_frac"] for r in ref_d]), 2) if ref_d else None
        at["ref_strand"] = [sum(1 for r in ref_d if not r["rev"]), sum(1 for r in ref_d if r["rev"])]
        at["alt_strand"] = [sum(1 for r in alt_d if not r["rev"]), sum(1 for r in alt_d if r["rev"])]
        at["alt_mqs"] = sorted(r["mq"] for r in alt_d)
        at["ref_mqs"] = sorted(r["mq"] for r in ref_d)
        at["alt_bqs"] = [r["bq"] for r in alt_d]
        at["alt_nms"] = sorted(r["nm"] for r in alt_d if r["nm"] is not None)
        at["ref_nm_med_max"] = ([statistics.median([r["nm"] for r in ref_d if r["nm"] is not None]),
                                 max(r["nm"] for r in ref_d if r["nm"] is not None)]
                                if ref_d and any(r["nm"] is not None for r in ref_d) else None)
        at["table"] = [{k: r[k] for k in ("rev", "mq", "start", "tend", "qi", "bq", "nm", "end_dist")}
                       for r in alt_d]
        minor, dominant = window_minority2(bam)
        at["window_minority_cols"] = {str(k): v for k, v in minor.items()}
        out[tag] = at
    out["_window_dominant_bases_pos_minus"] = None
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()