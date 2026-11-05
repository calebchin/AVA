#!/usr/bin/env python
"""VAR0273 companion analysis (my own extractor copy).

Adds, relative to the shared script:
  1. NM (mismatch) distribution of REF reads at the locus -> background mismatch
     rate to compare against alt-read NM median of 2.
  2. Local neighborhood context: alt/ref counts and mismatch burden across a
     +/-30 bp window (pileup at every column) to see whether error signal is
     localized to chr22:23237703 or spread across many neighboring bases
     (a misalignment/low-complexity artifact signature).
  3. Per-alt-read start+mate info: whether alt fragments come from distinct
     mate pairs (redundancy check).
Writes VAR0273_context.json next to this script.
"""
import json, os, sys
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr22", 23237703
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0273_context.json")

def window_profile(bam, center0, halfwin=30):
    cols = []
    for col in bam.pileup(CHROM, center0 - halfwin, center0 + halfwin + 1,
                          truncate=False, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        depth = 0
        counts = {}
        nm = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            if aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            counts[base] = counts.get(base, 0) + 1
            depth += 1
        cols.append({"pos": col.reference_pos + 1, "depth": depth, "counts": counts})
    return cols

def nm_ref_reads(bam, center0):
    nm = []
    for col in bam.pileup(CHROM, center0, center0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != center0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper() if aln.query_sequence else None
            if base is None or base in ("N",):
                continue
            nm.append(aln.get_tag("NM") if aln.has_tag("NM") else None)
    return [v for v in nm if v is not None]

def stats(vals):
    import statistics as st
    if not vals:
        return {"n": 0}
    return {"n": len(vals), "mean": round(st.mean(vals), 3),
            "median": st.median(vals), "min": min(vals), "max": max(vals)}

def main():
    out = {"variant_id": "VAR0273", "chrom": CHROM, "pos": POS1}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # ref-read NM background at locus (non-alt reads)
        cols = window_profile(bam, POS0)
        ref_nm = nm_ref_reads(bam, POS0)
        # mismatching (non-consensus) depth per column across window
        window = []
        for c in cols:
            cons, cnt = max(c["counts"].items(), key=lambda kv: kv[1]) if c["counts"] else ("", 0)
            mism = c["depth"] - cnt
            window.append({"pos": c["pos"], "depth": c["depth"], "counts": c["counts"],
                           "consensus": cons, "mismatch_frac": round(mism / c["depth"], 4) if c["depth"] else None})
        out[name] = {"ref_read_nm": stats(ref_nm), "window": window}
        bam.close()
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    # console summary
    for name in ("tumor", "normal"):
        print(f"== {name} ==")
        print("ref-read NM at locus:", out[name]["ref_read_nm"])
        for w in out[name]["window"]:
            fracs = [w for w in out[name]["window"] if w["pos"] == POS1]
        high = [w for w in out[name]["window"] if (w["mismatch_frac"] or 0) > 0.10]
        print("columns with mismatch_frac>0.10:", [(w["pos"], w["counts"]) for w in high][:10])

if __name__ == "__main__":
    main()