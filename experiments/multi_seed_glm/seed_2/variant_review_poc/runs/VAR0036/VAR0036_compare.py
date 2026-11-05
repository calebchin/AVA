import json, sys
from collections import defaultdict
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr3", 67167174
POS0 = POS - 1

bam = bam_access.open_tumor()
fetch_map = {}
for al in bam.fetch(CHROM, POS0, POS + 1):
    if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
        continue
    pairs = [(p[1], p[0]) for p in al.get_aligned_pairs(matches_only=True)]  # (refpos, qpos)
    qpos = dict((r, q) for r, q in pairs if r == POS0).get(POS0)
    if qpos is None:
        continue
    fetch_map[al.query_name] = dict(
        rev=al.is_reverse, raw=al.query_sequence[qpos].upper(),
        bq=int(al.query_qualities[qpos]), nm=int(al.get_tag("NM")) if al.has_tag("NM") else None,
        start=al.reference_start, qlen=al.query_length, qpos=qpos)

pile_map = {}
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        al = pr.alignment
        if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
            continue
        if pr.query_position is None or al.query_sequence is None:
            continue
        pile_map[al.query_name] = dict(rev=al.is_reverse, base=al.query_sequence[pr.query_position].upper()
                                       if al.query_sequence is not None else None,
                                       bq=int(al.query_qualities[pr.query_position]) if al.query_qualities is not None else None)
bam.close()

rows = []
for name, f in fetch_map.items():
    p = pile_map.get(name)
    rows.append(dict(read=name, rev=f["rev"], fetch_raw=f["raw"], pile_base=(p or {}).get("base"),
                     raw_rev_c=f["raw"] == "C", agree=(p or {}).get("base") == f["raw"], bq=f["bq"], nm=f["nm"],
                     start=f["start"], qlen=f["qlen"]))
print(json.dumps({
    "n_fetch": len(fetch_map), "n_pileup": len(pile_map),
    "mismatches_fetch_vs_pileup": [r["read"] for r in rows if not r["agree"]],
    "rev_reads": [r for r in rows if r["rev"]],
    "summary": {f"{r['fetch_raw']}:{'-' if r['rev'] else '+'}": 1 for r in rows},
}, indent=2)[:6000])