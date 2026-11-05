"""MD-tag / mismatch-position check for the 4 alt-supporting reads at VAR0287."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor
import json

POS0 = 46701462  # 0-based
QNAMES = set()
fh = open_tumor()
for p in fh.pileup("chr4", POS0, POS0 + 1, truncate=False, stepper="nofilter"):
    if p.reference_pos != POS0:
        continue
    for r in p.pileups:
        if r.alignment.query_sequence[r.query_position] == "T":
            QNAMES.add(r.alignment.query_name)

out = []
for p in fh.pileup("chr4", POS0 - 120, POS0 + 120, truncate=False, stepper="nofilter"):
    for r in p.pileups:
        a = r.alignment
        if a.query_name not in QNAMES or r.is_del or r.is_refskip:
            continue
        key = (a.query_name, a.reference_start)
        rec = next((x for x in out if x["qname"] == a.query_name), None)
        if rec is None:
            rec = {"qname": a.query_name, "start": a.reference_start,
                   "flag": a.flag, "nm": a.get_tag("NM") if a.has_tag("NM") else None,
                   "md": a.get_tag("MD") if a.has_tag("MD") else None,
                   "cigar": a.cigarstring, "alt_seen": False}
            out.append(rec)
        if r.alignment.query_sequence[r.query_position] != "C" and p.reference_pos == POS0:
            rec["alt_seen"] = True
        rec.setdefault("non_C_sites", []).append(
            (p.reference_pos, r.alignment.query_sequence[r.query_position]))
for rec in out:
    rec["non_C_sites"] = sorted(set(rec.get("non_C_sites", [])))
print(json.dumps(out, indent=2))