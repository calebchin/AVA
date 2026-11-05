"""Supplementary features for VAR0335 chr5:146427892 G>C, derived from my own
modified extractor copy's view of the data (uses bam_access helpers, read-only).
Adds: local mismatch hotspot scan (+/-30bp), ref-context around the locus,
per-read mismatch-position detail on alt reads, and background NM distribution.
Merges results into evidence.json under 'derived_features'.
"""
import json, sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

HERE = os.path.dirname(os.path.abspath(__file__))
POS = 146427892  # 1-based
WIN = 30

def scan(sample, label):
    bam = sample()
    alns = list(bam.fetch("chr5", POS - 1 - WIN, POS - 1 + WIN))
    # per-position non-ref counts among primary reads
    per_pos = {}          # pos -> {base: count}
    ref_pos = {}          # pos -> ref-consensus base among clearly-ref reads
    nm_by_read_class = {"alt": [], "ref": []}
    mism_pos_alt = []     # reference positions of extra mismatches on alt reads
    for a in alns:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_unmapped:
            continue
        seq = a.query_sequence
        quals = a.query_qualities
        labels = a.get_aligned_pairs(matches_only=True, with_seq=True)
        my_mm = []
        for qpos, rpos, refbase in labels:
            r1 = rpos + 1  # to 1-based
            base = seq[qpos]
            per_pos.setdefault(r1, {}).setdefault(base, 0)
            per_pos[r1][base] += 1
            if refbase and refbase != "N" and base.upper() != refbase.upper():
                my_mm.append(r1)
        # classify read by its base at the locus
        locus_base = None
        for qpos, rpos, _refbase in labels:
            if rpos + 1 == POS:
                locus_base = seq[qpos]
        if locus_base is not None:
            nm_by_read_class["alt" if locus_base == "C" else "ref"].append(a.get_tag("NM") if a.has_tag("NM") else None)
            if locus_base == "C":
                mism_pos_alt.extend(my_mm)
    # collapse per-pos
    summary = {}
    for p in sorted(per_pos):
        tot = sum(per_pos[p].values())
        top_base, top_n = max(per_pos[p].items(), key=lambda kv: kv[1])
        summary[p] = {"total": tot, "major": top_base, "major_frac": round(top_n / tot, 3),
                      "alt_like_C": round(per_pos[p].get("C", 0) / tot, 3)}
    hotspot = [p for p, v in summary.items()
               if v["total"] >= 15 and p != POS and v["major_frac"] < 0.9]
    return {
        "sample": label,
        "n_primary_reads_window": len(alns),
        "positions_with_major_frac_lt_0.9_excl_locus": hotspot,
        "window_pos_min": min(summary) if summary else None,
        "window_pos_max": max(summary) if summary else None,
        "nm_dist": {
            "alt_reads": nm_by_read_class["alt"],
            "ref_reads": nm_by_read_class["ref"],
        },
        "alt_extra_mismatch_positions": sorted(set(mism_pos_alt)),
        "per_pos": summary,
    }

def main():
    t = scan(open_tumor, "tumor")
    n = scan(open_normal, "normal")
    out_path = os.path.join(HERE, "evidence.json")
    with open(out_path) as f:
        ev = json.load(f)
    ev["derived_features"] = {
        "method": "custom pysam scan +/-30bp around chr5:146427892 via bam_access; primary non-duplicate reads only; per-position major-allele fractions, NM per read class, alt-read extra mismatch positions",
        "tumor": {k: v for k, v in t.items() if k != "per_pos"},
        "normal": {k: v for k, v in n.items() if k != "per_pos"},
        "tumor_per_pos": t["per_pos"],
        "normal_per_pos": n["per_pos"],
    }
    with open(out_path, "w") as f:
        json.dump(ev, f, indent=2)
    print("tumor hotspots(<0.9 major frac, excl locus):", t["positions_with_major_frac_lt_0.9_excl_locus"])
    print("normal hotspots(<0.9 major frac, excl locus):", n["positions_with_major_frac_lt_0.9_excl_locus"])
    print("tumor NM alt:", sorted(set(t["nm_dist"]["alt_reads"])), "counts:", {x: t["nm_dist"]["alt_reads"].count(x) for x in set(t["nm_dist"]["alt_reads"])})
    print("tumor NM ref:", {x: t["nm_dist"]["ref_reads"].count(x) for x in set(t["nm_dist"]["ref_reads"])})
    print("tumor alt-read extra mismatch positions:", t["alt_extra_mismatch_positions"])

if __name__ == "__main__":
    main()