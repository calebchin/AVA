#!/usr/bin/env python
"""VAR0016 extra features (my copy, run with -I): neighboring-position pileup context.

Adds, relative to the shared extractor (which I did NOT modify in place):
  * +/-25 bp window pileup around the locus: per-position consensus base and count of
    non-consensus reads, to reveal nearby variant clusters / indel-prone context that
    could drive misalignment rather than a true SNV.
  * Per alt-read mismatch density inside the window (bases disagreeing with the local
    consensus), to check whether alt reads carry clustered errors near the locus.
  * Read-position of the alt base as a fraction of read length (spread check).
Writes nothing outside runs/VAR0016.
"""
import json, os, sys, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr5", 5822795, "C", "T"
POS0 = POS1 - 1
WIN = 25


def window_features(bam):
    start, end = POS0 - WIN, POS0 + WIN + 1
    # pass 1: per-position base counts among primary, non-deleted reads
    counts = {}          # pos -> {base: count}
    alts_by_read = []    # per-read info for reads with ALT at locus
    for col in bam.pileup(CHROM, start, end, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if not (start <= p < end):
            continue
        c = counts.setdefault(p, {})
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            c[b] = c.get(b, 0) + 1
            if p == POS0 and b == ALT:
                alts_by_read.append((aln, q))

    def consensus(c):
        tot = sum(c.values())
        base, n = max(c.items(), key=lambda kv: kv[1]) if c else (None, 0)
        return base, n, tot

    per_pos = []
    for p in sorted(counts):
        base, n, tot = consensus(counts[p])
        per_pos.append({"pos": p + 1, "consensus": base, "agree": n, "total": tot,
                        "disagree": tot - n, "counts": counts[p]})

    # per alt-read mismatch density in window vs local consensus
    dens = []
    qfrac = []
    for aln, q in alts_by_read:
        seq = aln.query_sequence
        mism = 0
        obs = 0
        for pep in aln.get_aligned_pairs(with_seq=False):
            if pep[0] is None or pep[1] is None:
                continue
            rp = pep[1]
            qq = pep[0]
            if not (start <= rp < end):
                continue
            c = counts.get(rp)
            if not c:
                continue
            base, _, _ = consensus(c)
            b = seq[qq].upper()
            if b in "ACGT":
                obs += 1
                if b != base:
                    mism += 1
        dens.append({"nm_extra_in_window": mism, "observed": obs})
        qlen = aln.query_length or len(seq)
        qfrac.append(round(q / qlen, 3))
    return {"window": [start + 1, end],
            "per_position": per_pos,
            "alt_read_window_mismatch": {
                "n": len(dens),
                "mean_extra_mismatches": round(float(st.mean([d["nm_extra_in_window"] for d in dens])), 3) if dens else None,
                "max_extra_mismatches": max((d["nm_extra_in_window"] for d in dens), default=None),
                "mean_observed_bases": round(float(st.mean([d["observed"] for d in dens])), 1) if dens else None,
            },
            "alt_base_read_position_frac": {
                "n": len(qfrac),
                "mean": round(float(st.mean(qfrac)), 3) if qfrac else None,
                "min": min(qfrac) if qfrac else None,
                "max": max(qfrac) if qfrac else None,
                "frac_lt_0.15_or_gt_0.85": (round(sum(1 for f in qfrac if f < 0.15 or f > 0.85) / len(qfrac), 3)
                                            if qfrac else None),
            }}


out = {"tumor": window_features(bam_access.open_tumor()),
       "normal": window_features(bam_access.open_normal())}
dest = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_window_features.json")
with open(dest, "w") as f:
    json.dump(out, f, indent=1)
# console summary
for s in ("tumor", "normal"):
    d = out[s]
    print(f"== {s} ==")
    print("  positions with >0 disagreement:",
          [pp for pp in d["per_position"] if pp["disagree"] > 0][:12])
    print("  alt-window-mismatch:", d["alt_read_window_mismatch"])
    print("  alt read-position frac:", d["alt_base_read_position_frac"])
print("wrote", dest)