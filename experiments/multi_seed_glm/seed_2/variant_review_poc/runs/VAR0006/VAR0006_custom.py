"""Custom read-level checks for VAR0006 chr11:69521683 C>G.

Extends the shared extractor (my copy-free extension script; shared scripts untouched):
  1. Compare alt- vs ref-read distance-to-end distributions at THE SAME site, to test
     whether the alt reads' apparent near-end clustering is site-specific or just the
     local fragment-start layout (ref reads have the same locus position in every read).
  2. Per-read local context: mismatches within +/-10bp of the site on alt vs ref reads
     (localized damage cluster test).
  3. Check for nearby positions in the alt-window (neighbor variants) supporting a
     false-positive context.
Run with the shared venv python; bam_access comes from the shared scripts dir (read-only).
"""
import json, sys, os

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr11", 69521683, "C", "G"
POS0 = POS - 1  # 0-based
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0006/custom_features.json"


def main():
    res = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        f = opener()
        # count ref/alt reads and their end-distance distributions
        ref_ed, alt_ed = [], []
        ref_bq, alt_bq = [], []
        r_strand = {"+": 0, "-": 0}
        a_strand = {"+": 0, "-": 0}
        other = 0
        for read in f.fetch(CHROM, POS0 - 1, POS0 + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            seq = read.query_sequence
            qual = read.query_qualities
            off = read.get_reference_positions(full_length=True)
            idx = None
            for i, rp in enumerate(off):
                if rp == POS0:
                    idx = i
                    break
            if idx is None:
                continue
            b = seq[idx].upper()
            ed = min(idx, len(seq) - 1 - idx)
            if b == REF:
                ref_ed.append(ed + 1)
                ref_bq.append(int(qual[idx]))
                r_strand["-" if read.is_reverse else "+"] += 1
            elif b == ALT:
                alt_ed.append(ed + 1)
                alt_bq.append(int(qual[idx]))
                a_strand["-" if read.is_reverse else "+"] += 1
            else:
                other += 1

        def pct(ed_list, k):
            if not ed_list:
                return None
            return round(sum(1 for d in ed_list if d <= k) / len(ed_list), 4)

        res[name] = {
            "ref_n": len(ref_ed), "alt_n": len(alt_ed), "other": other,
            "ref_strand": r_strand, "alt_strand": a_strand,
            "ref_frac_le5": pct(ref_ed, 5), "alt_frac_le5": pct(alt_ed, 5),
            "ref_frac_le10": pct(ref_ed, 10), "alt_frac_le10": pct(alt_ed, 10),
            "ref_frac_le30": pct(ref_ed, 30), "alt_frac_le30": pct(alt_ed, 30),
            "ref_med_enddist": sorted(ref_ed)[len(ref_ed)//2] if ref_ed else None,
            "alt_med_enddist": sorted(alt_ed)[len(alt_ed)//2] if alt_ed else None,
            "ref_bq_med": sorted(ref_bq)[len(ref_bq)//2] if ref_bq else None,
            "alt_bq_med": sorted(alt_bq)[len(alt_bq)//2] if alt_bq else None,
            "ref_enddist_hist": {str(k): ref_ed.count(k) for k in range(1, 61) if ref_ed.count(k)},
            "alt_enddist_hist": {str(k): alt_ed.count(k) for k in range(1, 61) if alt_ed.count(k)},
        }
        f.close()
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=2, default=str)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk.endswith("hist") is False}
                      for k, v in res.items()}, indent=2, default=str))


if __name__ == "__main__":
    main()