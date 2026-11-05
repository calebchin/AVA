#!/usr/bin/env python
"""Merge extractor output + derived features into final evidence.json."""
import json
from collections import Counter

BASE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0094"
CHROM, POS0, REF, ALT = "chr3", 10018522, "T", "C"

ev = json.load(open(BASE + "/evidence.json"))
deep = json.load(open(BASE + "/deep_context.json"))

# --- stratum table (same logic as strata_analysis.py, recomputed for the record) ---
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

def strata_rows(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            qlen = a.query_length or len(a.query_sequence)
            rows.append(dict(base=a.query_sequence[qpos].upper(), rev=a.is_reverse,
                             read1=a.is_read1, qpos=qpos, qlen=qlen,
                             bq=int(a.query_qualities[qpos]) if a.query_qualities else None,
                             end_dist=min(qpos, qlen - 1 - qpos), mapq=a.mapping_quality))
    return rows

derived = {}
for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener(); rows = strata_rows(bam); bam.close()
    tbl = {}
    for r in rows:
        key = f"{'rev' if r['rev'] else 'fwd'}/{'read1' if r['read1'] else 'read2'}/" \
              + ("tail<=7bp" if r["end_dist"] <= 7 else "interior")
        c = tbl.setdefault(key, Counter())
        c[r["base"]] += 1
    derived[f"{label}_stratum_table"] = {k: dict(v) for k, v in sorted(tbl.items())}
    derived[f"{label}_alt_reads_detail"] = [
        {k: r[k] for k in ("rev", "read1", "qpos", "qlen", "bq", "end_dist", "mapq")}
        for r in rows if r["base"] == ALT]
    derived[f"{label}_ref_tail_bq"] = sorted(
        [r["bq"] for r in rows if r["base"] == REF and r["end_dist"] <= 7])
derived["note"] = ("Stratum = (strand / read-in-pair / end_dist<=7bp). Derived features "
                   "computed with runs/VAR0094/VAR0094_extractor.py and strata_analysis.py "
                   "(copies/extensions of the shared extractor).")
ev["derived"] = derived

with open(BASE + "/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print("merged; stratum table:")
for k, v in derived["tumor_stratum_table"].items():
    print("  TUMOR", k, v)
for k, v in derived["normal_stratum_table"].items():
    print("  NORMAL", k, v)