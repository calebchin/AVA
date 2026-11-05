"""Custom derived features for VAR0125 chr6:155025114 C>T.

Changes vs the shared extractor (which is copied unmodified as VAR0125_extractor.py):
  - NM distribution of REF reads vs ALT reads at the site (tumor), to see whether
    alt reads carry a systemic mismatch burden relative to ref reads.
  - Read-pair coordination: are alt reads' mates consistent (proper pairs, same
    fragment families)?
  - Wider window: count of alt T (and other non-ref) bases across +/-10bp in
    tumor and normal, to detect localized misalignment/motif artifacts.
  - Per-read full mismatch context for the 5 alt reads (base identity of
    neighboring mismatches) via get_forward_qualities/compare to reference.
"""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr6", 155025114 - 1  # 0-based
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0125/custom_features.json"

results = {}

def collect(af, label):
    rec = {"ref_nm": [], "alt_nm": [], "other": []}
    window = {}  # relative offset -> {"C":n,"T":n,"other":n}
    for rel in range(-10, 11):
        window[rel] = {"ref_read": 0, "T": 0, "other": 0, "depth": 0}
    for read in af.fetch(CHROM, POS0 - 10, POS0 + 11):
        if read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        if read.reference_start is None:
            continue
        p = POS0 - read.reference_start
        if not (0 <= p < len(seq) and read.reference_start <= POS0 < read.reference_end):
            continue
        idx = read.get_aligned_pairs(matches_only=False)
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        base = seq[p]
        if read.reference_start <= POS0 < read.reference_end:
            rec["depth_site"] = rec.get("depth_site", 0) + 1
        if base == "T":
            rec["alt_nm"].append(nm)
            read_pos = p
            # distance from nearest read end
            ed = min(read_pos, len(seq) - 1 - read_pos)
            rec.setdefault("alt_end_dists", []).append(ed)
            rec.setdefault("alt_detail", []).append({
                "qname": read.query_name, "strand": "-" if read.is_reverse else "+",
                "nm": nm, "mq": read.mapping_quality, "bq": qual[p],
                "start": read.reference_start + 1, "mate": read.next_reference_start + 1,
                "proper": read.is_proper_pair, "len": len(seq),
            })
        elif base == "C":
            if nm is not None:
                rec["ref_nm"].append(nm)
        else:
            rec["other"].append(base)
        # window counts
        for pair in read.get_aligned_pairs(matches_only=True):
            qpos, rpos = pair
            rel = rpos - POS0
            if -10 <= rel <= 10 and 0 <= qpos < len(seq):
                b = seq[qpos]
                w = window[rel]
                w["depth"] += 1
                if b == "T":
                    w["T"] += 1
                elif b != "C":
                    w["other"] += 1
                else:
                    w["ref_read"] += 1
    rec["ref_nm_summary"] = _sum(rec["ref_nm"])
    rec["alt_nm_summary"] = _sum(rec["alt_nm"])
    rec["window"] = {str(rel): v for rel, v in window.items() if v["depth"] > 0}
    results[label] = rec

def else_zero():
    return 0

def _sum(xs):
    xs = [x for x in xs if x is not None]
    if not xs:
        return {"n": 0}
    xs.sort()
    return {"n": len(xs), "median": xs[len(xs)//2], "min": xs[0], "max": xs[-1],
            "mean": sum(xs)/len(xs)}

t = open_tumor(); collect(t, "tumor"); t.close()
n = open_normal(); collect(n, "normal"); n.close()

import json
with open(OUT, "w") as f:
    json.dump(results, f, indent=2)

for lab, rec in results.items():
    print(f"== {lab} ==")
    print("  ref NM:", rec["ref_nm_summary"])
    print("  alt NM:", rec["alt_nm_summary"])
    print("  alt end dists:", rec.get("alt_end_dists"))
    for d in rec.get("alt_detail", []):
        print("   ", d)
    hot = {r: v for r, v in rec["window"].items() if v["T"] >= 3}
    print("  window positions with >=3 T reads:", hot)