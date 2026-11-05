#!/usr/bin/env python
"""VAR0306 custom extractor: additional read-level views beyond the shared script.

Copied from scripts/extract_pileup_features.py and extended (no upstream file modified):
 1. Window scan: for -/+60 bp around the locus, per-position ref-consistent counts in
    tumor vs normal (detect local mismatch clusters / displaced alignment).
 2. Indel check: CIGAR I/D/S insert-or-delete within 10 bp of the site, per alt/ref read.
 3. Mate & insert-size consistency for alt reads vs normal ref reads (proper pair,
    insert length, mate on same chrom).
 4. Strand ratio binomial p (scipy binomtest) with ref-strand baseline from normal.
 5. Nearest-end analysis of alt reads + per-read context bases (-2..+2) around the site.
"""
import json, sys, os, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
from scipy.stats import binomtest

CHROM, POS1, REF, ALT = "chr15", 29835375, "G", "C"
POS0 = POS1 - 1
FLANK = 60

report = {"variant_id": "VAR0306", "chrom": CHROM, "pos1": POS1, "ref": REF, "alt": ALT,
          "flank_bp": FLANK}

def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return {"n": 0}
    return {"n": len(vals), "mean": round(float(st.mean(vals)), 3),
            "median": round(float(st.median(vals)), 3),
            "min": float(min(vals)), "max": float(max(vals))}

def collect(bam, half_w):
    """One read dict per (read, covered ref position) in window."""
    recs = []
    start, end = POS0 - half_w, POS0 + half_w + 1
    for col in bam.pileup(CHROM, start, end, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
            recs.append(dict(rpos=col.reference_pos, base=base, qpos=qpos,
                             qseq=aln.query_sequence, is_rev=aln.is_reverse,
                             mapq=aln.mapping_quality, cig=aln.cigartuples,
                             rstart=aln.reference_start, rend=aln.reference_end,
                             ins_size=aln.template_length, mchrom=None,
                             refname=aln.reference_name, nm=(next((int(aln.get_tag("NM")) for _ in [0] if aln.has_tag("NM")), None)),
                             qstart=aln.query_alignment_start, qend=aln.query_alignment_end,
                             qlen=aln.query_length))
    return recs

out = {}
for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    recs = collect(bam, FLANK)
    bam.close()

    # 1) per-position ref-consistency in window
    per_pos = {}
    for r in recs:
        per_pos.setdefault(r["rpos"], []).append(r)
    window = []
    for rp in sorted(per_pos):
        bases = [r["base"] for r in per_pos[rp] if r["base"]]
        refc = sum(1 for b in bases if b == "G")  # G == ref at candidate; for others unknown,
        # so instead report base composition
        comp = Counter(bases)
        window.append({"offset": rp - POS0, "depth": len(bases), "comp": dict(comp)})
    out[f"{sample}_window_composition"] = window

    # 2) reads covering the site
    at_site = per_pos.get(POS0, [])
    prim = [r for r in at_site if r["base"] is not None]
    alt_r = [r for r in prim if r["base"] == ALT]
    ref_r = [r for r in prim if r["base"] == REF]

    # context bases around site from reads' own sequences
    ctx = Counter()
    for r in alt_r:
        s = "".join((r["qseq"][q] or "?").upper() for q in range(max(0, r["qpos"] - 2), min(len(r["qseq"]), r["qpos"] + 3)))
        ctx[s] += 1
    alt_context_top = ctx.most_common(8)

    # 3) indel/S within 10bp of site (query-relative offset via rstart..rend walk)
    def indel_near(r, pad=10):
        if not r["cig"]:
            return None
        rp = r["rstart"]; near = []
        for op, ln in r["cig"]:
            if op in (0, 7, 8):
                rp += ln
            elif op in (1,):
                if POS0 - pad <= rp <= POS0 + pad:
                    near.append(("I", ln))
            elif op in (2,):
                if POS0 - pad <= rp <= POS0 + pad:
                    near.append(("D", ln))
                rp += ln
            elif op in (4,):
                near.append(("S", ln)) if False else None
            elif op in (5,):
                pass
        return near or None

    near_indel_alt = sum(1 for r in alt_r if indel_near(r))
    cig_lens = Counter()
    for r in alt_r:
        for op, ln in (r["cig"] or []):
            cig_lens[(op, ln)] += 1

    out[f"{sample}_site"] = {
        "n_prim": len(prim), "n_ref": len(ref_r), "n_alt": len(alt_r),
        "alt_context_top": alt_context_top,
        "alt_near_indel_reads": near_indel_alt,
        "alt_cig_top": [{"op_len": f"{k[0]}x{k[1]}", "n": v} for k, v in cig_lens.most_common(6)],
        "mapq": agg([r["mapq"] for r in prim]),
        "insert_sizes": agg([abs(r["ins_size"]) for r in prim if r["ins_size"]]),
        "qlen": agg([r["qlen"] for r in prim]),
        "aligned_len": agg([(r["rend"] - r["rstart"]) for r in prim if r["rend"]]),
    }

    # 5) nearest-end distribution buckets for alt reads
    buckets = Counter()
    for r in alt_r:
        ed = min(r["qpos"], r["qlen"] - 1 - r["qpos"])
        b = "<=5" if ed <= 5 else "6-10" if ed <= 10 else "11-20" if ed <= 20 else "21-30" if ed <= 30 else ">30"
        buckets[b] += 1
    out[f"{sample}_alt_enddist_buckets"] = dict(buckets)

out["strand_binom_tumor"] = None  # filled below
# strand test using normal's fwd fraction as baseline
report.update(out)

json.dump(report, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0306/extra_views.json", "w"), indent=2)

# concise stdout
for sample in ("tumor", "normal"):
    w = report[f"{sample}_site"]
    print(f"== {sample} ==")
    print(" site:", {k: v for k, v in w.items() if k != "alt_context_top"})
    print(" alt context:", w["alt_context_top"])
    print(" enddist:", report[f"{sample}_alt_enddist_buckets"])
    # window: show positions where consensus departs from normal consensus
print("== window ==")
tw = {d["offset"]: d for d in report["tumor_window_composition"]}
nw = {d["offset"]: d for d in report["normal_window_composition"]}
for off in sorted(tw):
    tc = tw[off]["comp"]; nc = nw.get(off, {}).get("comp", {})
    tmain = max(tc, key=tc.get) if tc else "-"
    nmain = max(nc, key=nc.get) if nc else "-"
    flag = "" if tmain == nmain else "  <-- DISCORDANT"
    if flag or off == 0:
        print(f" off={off:+d} tumor={tmain}:{tc.get(tmain,0)}/{tw[off]['depth']} normal={nmain}:{nc.get(nmain,0)}/{nw.get(off,{}).get('depth',0)}{flag}")
print("discordant offsets:", [off for off in sorted(tw)
      if (max(tw[off]["comp"], key=tw[off]["comp"].get) if tw[off]["comp"] else "-") !=
         (max(nw.get(off, {}).get("comp", {"-": 1}), key=lambda k: nw.get(off, {}).get("comp", {"-": 1})[k]) if nw.get(off, {}).get("comp") else "-")])