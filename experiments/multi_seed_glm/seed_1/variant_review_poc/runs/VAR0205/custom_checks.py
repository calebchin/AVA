"""VAR0205 custom checks (my own copy-driven analysis, run from my run dir).

Adds, vs the shared extractor:
  1. "clean support" definition: alt reads with MQ>=30 AND end_dist>10 AND
     softclip==0 AND BQ>=30  (a variant must survive strict filtering)
  2. local error-context scan: per-base mismatch profile across
     chr7:225993-226033 in tumor & normal, to see if this locus sits in a
     low-level noise / read-end artifact hotspot.
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 226013, "T", "C"
WIN_LO, WIN_HI = POS - 20, POS + 20  # 1-based inclusive


def aligned_base(read, pos0):
    """Return (base, bq) aligned to 0-based ref pos, else (None, None)."""
    qp = read.get_reference_positions(full_length=False)
    try:
        qpos = qp.index(pos0)
    except ValueError:
        return None, None
    return read.query_sequence[qpos], read.query_qualities[qpos]


def strand(read):
    return "-" if read.is_reverse else "+"


def full_table(bam, label):
    out = []
    for read in bam.fetch(CHROM, POS - 1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        qpos = read.get_reference_positions(full_length=False)
        try:
            qi = qpos.index(POS - 1)
        except ValueError:
            continue
        b = read.query_sequence[qi]
        bq = read.query_qualities[qi]
        ed_start = (POS - 1) - read.reference_start
        ed_end = read.reference_end - 1 - (POS - 1)
        ed = min(ed_start, ed_end)
        soft = read.query_alignment_start + max(0, read.query_length - read.query_alignment_end)
        out.append({
            "qname": read.query_name,
            "base": b,
            "strand": strand(read),
            "mapq": read.mapping_quality,
            "bq": bq,
            "end_dist": ed,
            "softclip": soft,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "start": read.reference_start,
        })
    return out


def window_mismatch_profile(bam, label):
    """Count non-ref bases at every position in the window, among reads overlapping POS."""
    prof = {}
    for p0 in range(WIN_LO - 1, WIN_HI):
        cnt = collections.Counter()
        n = 0
        for read in bam.fetch(CHROM, p0, p0 + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            if read.mapping_quality < 1:
                continue
            b, _ = aligned_base(read, p0)
            if b is None:
                continue
            n += 1
            cnt[b] += 1
        prof[p0 + 1] = {"depth": n, "counts": dict(cnt)}
    return prof


def main():
    report = {}
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()
        tab = full_table(bam, label)
        alts = [r for r in tab if r["base"] == ALT]
        refs = [r for r in tab if r["base"] == REF]
        clean_alt = [r for r in alts if r["mapq"] >= 30 and r["end_dist"] > 10 and not r["softclip"] and (r["bq"] or 0) >= 30]
        clean_ref = [r for r in refs if r["mapq"] >= 30 and r["end_dist"] > 10 and not r["softclip"] and (r["bq"] or 0) >= 30]
        report[label] = {
            "n_at_site": len(tab),
            "ref": len(refs), "alt": len(alts),
            "alt_rows": alts,
            "clean_alt": len(clean_alt), "clean_ref": len(clean_ref),
            "clean_alt_vaf": round(len(clean_alt) / max(1, len(clean_alt) + len(clean_ref)), 4),
            "raw_vaf": round(len(alts) / max(1, len(tab)), 4),
            "filter_fail_counts": {
                "mapq_lt30": sum(1 for r in alts if r["mapq"] < 30),
                "end_dist_le10": sum(1 for r in alts if r["end_dist"] <= 10),
                "softclipped": sum(1 for r in alts if r["softclip"] > 0),
                "bq_lt30": sum(1 for r in alts if (r["bq"] or 0) < 30),
            },
            "window_profile": window_mismatch_profile(bam, label),
        }
        bam.close()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_checks.json"), "w") as f:
        json.dump(report, f, indent=1)
    for label in ("tumor", "normal"):
        r = report[label]
        print(f"{label}: site ref/alt={r['ref']}/{r['alt']} (raw vaf {r['raw_vaf']})  CLEAN ref/alt={r['clean_ref']}/{r['clean_alt']} (clean vaf {r['clean_alt_vaf']})")
        print(f"  alt filter failures: {r['filter_fail_counts']}")
        for row in r["alt_rows"]:
            print(f"  alt read {row['qname']} st={row['strand']} bq={row['bq']} mq={row['mapq']} ed={row['end_dist']} sc={row['softclip']} nm={row['nm']} start={row['start']}")
    tprof = report["tumor"]["window_profile"]
    nprof = report["normal"]["window_profile"]
    print("window: pos depth tumor(alt) normal(alt)  [bases other than ref-consensus]")
    for p in range(WIN_LO, WIN_HI + 1):
        t, n = tprof.get(p, {"depth": 0, "counts": {}}), nprof.get(p, {"depth": 0, "counts": {}})
        talt = " ".join(f"{k}:{v}" for k, v in t["counts"].items() if k != "A")
        print(p, t["depth"], t["counts"], "|", n["depth"], n["counts"])


if __name__ == "__main__":
    main()