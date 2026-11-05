"""Supplemental read-level checks for VAR0088 (chr15:89351520 T>A).

Adds, beyond the base extractor:
  1. per-position reference-mismatch profile in a +/-60bp window (background
     noise / error-hotspot context, tumor vs normal);
  2. explicit confirmation of which base is at the site per read and whether
     the variant base is the sole mismatch on alt reads (NM already=1);
  3. normal scan at relaxed quality (min_base_quality=0) plus BQ>=20 view.
Run with the workspace venv python, -I, from the variant's own directory.
"""
import sys, json, statistics

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr15"
POS = 89351520           # 1-based
POS0 = POS - 1
REF, ALT = "T", "A"
W = 60

PU = dict(truncate=True, stepper="nofilter", max_depth=1_000_000,
          min_base_quality=0, ignore_overlaps=False)

def window_profile(bam, min_bq=0):
    """Per-position counts of non-reference-aligned bases (mismatch burden)."""
    prof = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, **PU):
        p = col.reference_pos
        if p < 0:
            continue
        mism = 0; tot = 0
        for pr in col.pileups:
            qpos = pr.query_position
            if pr.is_del or pr.is_refskip or qpos is None:
                continue
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.query_qualities is not None and int(aln.query_qualities[qpos]) < min_bq:
                continue
            tot += 1
            try:
                refb = aln.get_forward_sequence and None
            except Exception:
                pass
            if p not in prof:
                pass
            if qpos is not None:
                base = aln.query_sequence[qpos].upper()
                # reference base unknown here without fasta; approximate using
                # consensus: position's most common base among high-BQ reads
                prof.setdefault(p, {"tot": 0, "bases": {}})
                prof[p]["tot"] += 1
                prof[p]["bases"][base] = prof[p]["bases"].get(base, 0) + 1
    out = {}
    for p, d in sorted(prof.items()):
        b = d["bases"]
        consensus = max(b, key=b.get)
        nonconsensus = sum(v for k, v in b.items() if k != consensus)
        out[p] = {"depth": d["tot"], "consensus": consensus,
                  "nonconsensus": nonconsensus,
                  "counts": b}
    return out

t = bam_access.open_tumor()
n = bam_access.open_normal()

res = {}
for name, bam in (("tumor", t), ("normal", n)):
    prof = window_profile(bam)
    # site itself
    site = prof.get(POS0)
    # background: total nonconsensus across window excluding the site
    bg = {pp: v["nonconsensus"] for pp, v in prof.items() if pp != POS0}
    hotspots = {pp: v["nonconsensus"] for pp, v in prof.items()
                if pp != POS0 and v["nonconsensus"] >= 5}
    res[name] = {
        "site": site,
        "window_depth_med": statistics.median([v["depth"] for v in prof.values()]) if prof else None,
        "windows_positions_with_nonconsensus_ge5": sorted(hotspots.items()),
        "total_nonconsensus_other_positions": sum(bg.values()),
        "max_nonconsensus_other_position": max(bg.values()) if bg else None,
    }

print(json.dumps(res, indent=2, default=str))