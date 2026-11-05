"""Modified copy of extract_pileup_features.py (VAR0339).

Changes vs the shared script (declared per instructions):
  1. Added a flanking sweep: for chr17:40294636 +-30bp it counts per-position
     base composition (A/C/G/T/other) among primary, non-duplicate reads,
     plus per-position mean MAPQ and mean NM, for TUMOR and NORMAL. This
     contextualizes the unusual tumor VAF=1.0 (ref_count=0): distinguishes a
     real mutation(+possible copy-loss/LOH) from a local misalignment window
     (which would show many mismatched/low-MQ reads across the window).
  2. Added tumor/normal depth ratio over the window (copy-number signal).
  3. The single-locus feature code is unchanged and, for redundancy, the
     single-locus numbers are recomputed here and cross-checked against the
     shared extractor's evidence.json (loaded read-only, same locus).

Runs a window pileup only; emits no verdict.
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM = "chr17"
POS = 40294636          # 1-based
FLANK = 30
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0339/evidence.json"


def sweep(bam, label):
    p0 = POS - 1
    cols = {}
    for col in bam.pileup(CHROM, p0 - FLANK, p0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        per = {"A": 0, "C": 0, "G": 0, "T": 0, "other": 0}
        mqs, nms = [], []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
            per[base if base in ("A", "C", "G", "T") else "other"] += 1
            mqs.append(int(aln.mapping_quality))
            try:
                nms.append(int(aln.get_tag("NM")))
            except KeyError:
                pass
        depth = sum(per.values())
        cols[col.reference_pos + 1] = {
            "depth": depth, **per,
            "mean_mq": round(st.mean(mqs), 1) if mqs else None,
            "mean_nm": round(st.mean(nms), 2) if nms else None,
        }
    return label, cols


def main():
    ev = json.load(open(OUT))  # shared extractor output, written by my earlier run
    added = {"variant_id": ev["variant_id"], "locus": ev["locus"],
             "custom_window_sweep": {"flank_bp": FLANK}}
    all_depths = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        _, res = sweep(bam, label)
        all_depths[label] = {int(k): v for k, v in res.items()}
        bam.close()
    # cross-check single-locus numbers match shared extractor
    t = all_depths["tumor"][POS]; n = all_depths["normal"][POS]
    added["custom_window_sweep"]["crosscheck"] = {
        "tumor_locus": {"depth": t["depth"], "A": t["A"], "G": t["G"], "C": t["C"], "T": t["T"],
                        "ev_ref": ev["tumor"]["ref_count"], "ev_alt": ev["tumor"]["alt_count"]},
        "normal_locus": {"depth": n["depth"], "A": n["A"], "G": n["G"], "C": n["C"], "T": n["T"],
                         "ev_ref": ev["normal"]["ref_count"], "ev_alt": ev["normal"]["alt_count"]},
    }
    depths_t = [v["depth"] for k, v in all_depths["tumor"].items() if k != str(POS)]
    depths_n = [v["depth"] for k, v in all_depths["normal"].items() if k != str(POS)]
    added["custom_window_sweep"]["window_summary"] = {
        "tumor_depth_mean": round(st.mean(depths_t), 1),
        "tumor_depth_min": min(depths_t), "tumor_depth_max": max(depths_t),
        "normal_depth_mean": round(st.mean(depths_n), 1),
        "normal_depth_min": min(depths_n), "normal_depth_max": max(depths_n),
        "ratio_around_locus": round(st.mean(depths_t) / st.mean(depths_n), 3),
        "window_depth_ratio_min": round(min(min(depths_t) / max(depths_n), min(depths_n) / max(depths_t)), 3),
    }
    # other positions with non-ref/non-ref-base signal: count positions where any
    # base differs from majority in >10% of reads (potential nearby variant/misalignment)
    hot = []
    refmap = None  # majority base in NORMAL = reference base proxy per position
    for k in sorted(all_depths["normal"], key=int):
        nv = all_depths["normal"][k]
        maj = max(("A", "C", "G", "T"), key=lambda b: nv[b])
        tv = all_depths["tumor"][k]
        tv2 = {b: tv[b] for b in ("A", "C", "G", "T")}
        alt_b = max(tv2, key=lambda b: tv2[b])
        frac = tv2[alt_b] / tv["depth"] if tv["depth"] else 0
        if alt_b != maj and frac > 0.10:
            hot.append({"pos": int(k), "normal_maj": maj, "tumor_alt": alt_b,
                        "tumor_frac": round(frac, 3), "tumor_depth": tv["depth"]})
    added["custom_window_sweep"]["tumor_nonconsensus_positions_gt10pct"] = hot
    json.dump({"added_features": added}, open(
        "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0339/window_sweep.json", "w"),
        indent=2)
    print(json.dumps(added, indent=2))


if __name__ == "__main__":
    main()