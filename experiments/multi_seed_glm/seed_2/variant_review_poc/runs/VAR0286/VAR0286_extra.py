#!/usr/bin/env python
"""Custom read-level deep-dive for VAR0286 (chr12:85701891 G>T).

My own copy/extension of the shared extractor logic. Reads only the two
alignment files via the bam_access helper (unmodified, imported read-only
from the shared scripts dir). Adds:
  - local reference context (from ref reads) around the locus
  - per-alt-read mismatch maps within +/-40bp of the locus (where, what base)
  - ref-read NM baseline and per-base BQ around locus
  - alt vs ref read length, clip, mate info, start positions
"""
import sys, os, json, statistics as st
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr12", 85701891, "G", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0286/extra_features.json"


def mismatches_near(aln, pos0, window=40):
    """List (ref_pos, refbase->querybase, bq) mismatches within window bp of pos0."""
    out = []
    seq = aln.query_sequence
    qual = aln.query_qualities
    if seq is None:
        return out
    for pair in aln.get_aligned_pairs(matches_only=True):
        qp, rp = pair
        if rp is None or qp is None:
            continue
        if abs(rp - pos0) > window:
            continue
        rb = bam_access.ref_base(CHROM, rp) if hasattr(bam_access, "ref_base") else None
        qb = seq[qp].upper()
        bq = int(qual[qp]) if qual is not None else None
        out.append(dict(pos=rp, query_base=qb, bq=bq))
    return out


def main():
    res = {"chrom": CHROM, "pos": POS1, "ref": REF, "alt": ALT}
    for name in ("tumor", "normal"):
        bam = bam_access.open_tumor() if name == "tumor" else bam_access.open_normal()
        base_at = None
        ref_reads, alt_reads = [], []
        for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if aln.is_unmapped:
                continue
            qpos = None
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if rp == POS0:
                    qpos = qp
                    break
            if qpos is None:
                continue
            seq = aln.query_sequence
            qual = aln.query_qualities
            base = seq[qpos].upper() if seq else None
            bq = int(qual[qpos]) if (qual is not None and qpos is not None) else None
            rec = dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse),
                read_len=len(seq) if seq else None,
                start=aln.reference_start,
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                clip_l=sum(l for o, l in (aln.cigartuples or []) if o == 4),
                clip_r=sum(l for o, l in (aln.cigartuples or []) if o == 4),
            )
            # local context: query bases +/-5bp aligned around the locus
            ctx = {}
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if rp is not None and abs(rp - POS0) <= 5 and qp is not None:
                    ctx[rp - POS0] = seq[qp].upper() if seq else None
            rec["context"] = ctx
            rec["mismatches_win40"] = mismatches_near(aln, POS0)
            if base == ALT:
                alt_reads.append(rec)
            elif base == REF:
                ref_reads.append(rec)
                if base_at is None:
                    base_at = base
        res[name] = dict(
            n_ref=len(ref_reads), n_alt=len(alt_reads), observed_base_at_site=base_at,
            ref_nm=[r["nm"] for r in ref_reads],
            ref_bq=[r["bq"] for r in ref_reads],
            alt_detail=alt_reads,
            ref_fwd=sum(1 for r in ref_reads if not r["rev"]),
            ref_rev=sum(1 for r in ref_reads if r["rev"]),
        )
        # alt read start positions and read names handled without names (privacy-neutral)
        res[name]["alt_starts"] = sorted(set(r["start"] for r in alt_reads))
        # consensus context from ref reads, forward-strand orientation
        ctxc = {}
        for off in range(-5, 6):
            bases = Counter(r["context"].get(off) for r in ref_reads)
            ctxc[off] = bases.most_common(1)[0][0] if bases and any(bases) else None
        res[name]["ref_consensus_context"] = ctxc
        bam.close()
    with open(OUT, "w") as f:
        json.dump(res, f, indent=2)
    # console summary
    t = res["tumor"]
    print("tumor ref NM dist:", Counter(t["ref_nm"]))
    print("tumor observed base:", t["observed_base_at_site"])
    for i, r in enumerate(t["alt_detail"]):
        mm = [(m["pos"] - POS1, m["query_base"]) for m in r["mismatches_win40"]]
        print(f"altread{i}: strand={'-' if r['rev'] else '+'} bq={r['bq']} mapq={r['mapq']} nm={r['nm']} "
              f"len={r['read_len']} start={r['start']} clips={r['clip_l']}/{r['clip_r']}")
        print("   context:", "".join(r["context"].get(o, "?") for o in range(-5, 6)))
        print("   mismatches(±40bp):", mm)
    n = res["normal"]
    print("normal ref NM dist:", Counter(n["ref_nm"]))
    print("n tumor ref fwd/rev:", t["ref_fwd"], t["ref_rev"])


if __name__ == "__main__":
    main()