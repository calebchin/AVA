#!/usr/bin/env python
"""VAR0120 custom extra-feature extractor (per-read, retrying).

Extra checks beyond the shared extract_pileup_features.py output:
  - local sequence context (window base counts +/-7bp)
  - other non-G non-T mismatches within the window on alt vs ref reads
  - per-alt-read mate positions (distinct fragments / overlap check)
"""
import sys, json, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS = "chr1", 30369937
REF, ALT = "G", "T"
W = 7
START0 = POS - 1  # 0-based

def with_retry(fn, tries=4):
    last = None
    for i in range(tries):
        try:
            return fn()
        except Exception as e:
            last = e
            time.sleep(2 * (i + 1))
    raise last

def run_sample(opener):
    def body():
        f = opener()
        win_base_counts = {}
        alts, refs = [], []
        for r in f.fetch(CHROM, START0 - W, START0 + W + 1):
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            rec = {"name": r.query_name, "start": r.reference_start + 1,
                   "strand": "-" if r.is_reverse else "+",
                   "mate_pos": r.next_reference_start + 1,
                   "mq": r.mapping_quality,
                   "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                   "extra_mismatch_win": 0, "var_base": None, "var_bq": None}
            for q, ref in r.get_aligned_pairs(matches_only=False):
                if q is None or ref is None:
                    continue
                if START0 - W <= ref <= START0 + W:
                    if ref != START0:
                        if r.query_sequence[q] != ALT:
                            rec["extra_mismatch_win"] += 1
                    else:
                        rec["var_base"] = r.query_sequence[q]
                        rec["var_bq"] = r.query_qualities[q] if r.query_qualities else 0
                    win_base_counts[ref + 1] = win_base_counts.get(ref + 1, {})
                    b = r.query_sequence[q]
                    win_base_counts[ref + 1][b] = win_base_counts[ref + 1].get(b, 0) + 1
            if rec["var_base"] is None:
                continue  # no base aligned at the exact position
            (alts if rec["var_base"] == ALT else refs).append(rec)
        f.close()
        return {"window_base_counts": {str(k): v for k, v in sorted(win_base_counts.items())},
                "alts": alts, "refs": refs}
    return with_retry(body)

def summarize(name, s):
    alts, refc = s["alts"], s["refs"]
    return {
        "n_alt": len(alts),
        "n_ref": len(refc),
        "alt_distinct_qnames": len(set(r["name"] for r in alts)),
        "alt_distinct_starts": len(set(r["start"] for r in alts)),
        "alt_mate_positions_sorted": sorted(set(r["mate_pos"] for r in alts)),
        "alt_nm_values": sorted(set(r["nm"] for r in alts)),
        "ref_nm_values": sorted(set(r["nm"] for r in refc)),
        "alt_extra_mismatch_win_list": sorted(r["extra_mismatch_win"] for r in alts),
        "ref_extra_mismatch_win_median": (sorted(r["extra_mismatch_win"] for r in refc)
                                          [len(refc)//2] if refc else None),
        "alt_extra_mismatch_win_max": max((r["extra_mismatch_win"] for r in alts), default=None),
        "var_position_base_counts": s["window_base_counts"].get(str(POS)),
        "neighbor_nonref_positions": {k: {b: c for b, c in v.items() if c < max(v.values())}
                                      for k, v in s["window_base_counts"].items()
                                      if k != str(POS) and len(v) > 1},
        "alt_read_table": alts,
    }

def main():
    out = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        out[name] = summarize(name, run_sample(opener))
    path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0120/evidence.json"
    with open(path) as fh:
        ev = json.load(fh)
    ev["custom_extra_features"] = out
    with open(path, "w") as fh:
        json.dump(ev, fh, indent=2)
    short = {k: {kk: vv for kk, vv in v.items() if kk != "alt_read_table"} for k, v in out.items()}
    print(json.dumps(short, indent=2))

if __name__ == "__main__":
    main()