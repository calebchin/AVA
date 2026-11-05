#!/usr/bin/env python
"""VAR0313 extra context features (local copy, run inside VAR0313 workdir).

1. Neighboring minor-allele SNV context +/-300bp in tumor and normal
   (primary non-dup reads, BQ>=20): is the candidate inside a cluster of
   mismatches (misalignment sign)?
2. Indel events within +/-30bp of the locus (adjacent indel -> phantom SNV).
3. LOH cross-check: positions where NORMAL is heterozygous-like
   (minor allele n>=4, 0.15<=frac<=0.85, tot>=15) -> what does TUMOR show?
   Tumor homozygous-major at germline-het sites means LOH, which makes an
   observed tumor VAF=1.0 at the candidate biologically coherent.
Only alignment data via bam_access is read.
"""
import json
import sys

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM = "chr8"
POS = 66816933
FLANK = 300
INDEL_WIN = 30
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0313/context_scan.json"


def scan_pileup(bam, start1, end1, collect_het=True):
    """pos1 -> {'counts': {base:[n, mean_bq]}, 'tot': n, 'del': n, 'ins': n}."""
    out = {}
    for col in bam.pileup(CHROM, start1 - 1, end1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        pos1 = col.reference_pos + 1
        counts, d, i = {}, 0, 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            d += pr.is_del
            i += pr.indel
            qpos = pr.query_position
            if qpos is None:
                continue
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0
            if bq < 20:
                continue
            b = aln.query_sequence[qpos].upper()
            rec = counts.setdefault(b, [0, 0])
            rec[0] += 1
            rec[1] += bq
        tot = sum(v[0] for v in counts.values())
        for v in counts.values():
            v[1] = round(v[1] / v[0], 1) if v[0] else 0.0
        out[pos1] = {"counts": counts, "tot": tot, "del": d, "indel": i}
    return out


def minor_alleles(pu):
    rows = []
    for pos1 in sorted(pu):
        r = pu[pos1]
        if r["tot"] < 15:
            continue
        bases = [(b, v) for b, v in r["counts"].items() if v[0] > 0]
        if not bases:
            continue
        top_b, top_v = max(bases, key=lambda kv: kv[1][0])
        for b, v in bases:
            if b == top_b:
                continue
            frac = v[0] / r["tot"]
            if v[0] >= 4 and frac >= 0.10:
                rows.append({"pos": pos1, "major": top_b, "minor": b,
                             "minor_n": v[0], "tot": r["tot"],
                             "frac": round(frac, 3),
                             "minor_mean_bq": v[1]})
        if 0.15 <= (r["tot"] - top_v[0]) / r["tot"] <= 0.85 and (r["tot"] - top_v[0]) >= 4:
            # het-like locus (minor-side allele against dominant)
            minor_b = min(bases, key=lambda kv: kv[1][0])[0]
            rows_het = [x for x in rows if x["pos"] == pos1]
            if rows_het:
                pass
    return rows


def het_like(pu):
    """Positions with a clear dominant base and a sizable minority (>=4 reads, 15-85%)."""
    out = []
    for pos1 in sorted(pu):
        r = pu[pos1]
        if r["tot"] < 15:
            continue
        bases = [(b, v) for b, v in r["counts"].items() if v[0] > 0]
        if len(bases) < 2:
            continue
        basis = sorted(bases, key=lambda kv: -kv[1][0])
        major_b, major_v = basis[0]
        minor_b, minor_v = basis[1]
        frac = minor_v[0] / r["tot"]
        if minor_v[0] >= 4 and 0.15 <= frac <= 0.85:
            out.append({"pos": pos1, "major": major_b, "minor": minor_b,
                        "minor_n": minor_v[0], "tot": r["tot"],
                        "frac": round(frac, 3), "minor_mean_bq": minor_v[1]})
    return out


def indel_near(pu):
    return {str(p): {"del": v["del"], "ins": v["indel"], "tot": v["tot"]}
            for p, v in pu.items() if abs(p - POS) <= INDEL_WIN and (v["del"] or v["indel"])}


def main():
    tb = bam_access.open_tumor()
    nb = bam_access.open_normal()
    try:
        t_pu = scan_pileup(tb, POS - FLANK, POS + FLANK)
        n_pu = scan_pileup(nb, POS - FLANK, POS + FLANK)
    finally:
        tb.close()
        nb.close()

    report = {
        "tumor_minor_alleles_ge10pct": minor_alleles(t_pu),
        "normal_minor_alleles_ge10pct": minor_alleles(n_pu),
        "normal_het_like": het_like(n_pu),
        "tumor_het_like": het_like(t_pu),
        "tumor_indels_near": indel_near(t_pu),
        "normal_indels_near": indel_near(n_pu),
        "locus": {
            "tumor": t_pu.get(POS),
            "normal": n_pu.get(POS),
        },
    }

    # tumor allele counts at each normal-het-like position
    sites = sorted({h["pos"] for h in report["normal_het_like"]})
    report["tumor_at_normal_het_sites"] = [
        {"pos": p, "tumor": t_pu.get(p), "normal_het": next(h for h in report["normal_het_like"] if h["pos"] == p)}
        for p in sites if p in t_pu
    ]

    with open(OUT, "w") as f:
        json.dump(report, f, indent=2)

    print("NORMAL het-like sites (n=%d):" % len(report["normal_het_like"]))
    for h in report["normal_het_like"]:
        print("  ", h)
    print("\nTUMOR at those sites:")
    for r in report["tumor_at_normal_het_sites"]:
        t = r["tumor"]
        print("  pos", r["pos"], "tumor_tot", t["tot"],
              {b: v[0] for b, v in sorted(t["counts"].items(), key=lambda kv: -kv[1][0])},
              "| normal:", r["normal_het"])
    print("\nTUMOR het-like sites (n=%d):" % len(report["tumor_het_like"]))
    for h in report["tumor_het_like"]:
        print("  ", h)
    print("\nTUMOR minor-allele SNVs >=10% near locus:",
          [r for r in report["tumor_minor_alleles_ge10pct"]])
    print("NORMAL minor-allele SNVs >=10% near locus:",
          [r for r in report["normal_minor_alleles_ge10pct"]])
    print("\nIndels near locus tumor:", report["tumor_indels_near"])
    print("Indels near locus normal:", report["normal_indels_near"])
    print("\nLocus counts:")
    print("  tumor  :", report["locus"]["tumor"])
    print("  normal :", report["locus"]["normal"])


if __name__ == "__main__":
    main()