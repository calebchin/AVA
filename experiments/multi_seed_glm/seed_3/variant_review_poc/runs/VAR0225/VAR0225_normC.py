import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import json, pysam, bam_access
POS0 = 155513178 - 1
bam = bam_access.open_normal()
rows = []
for r in bam.fetch("chr7", POS0, POS0 + 1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    off = None
    for qi, ri, base in zip(range(len(r.query_sequence)), r.get_reference_positions(), r.query_sequence):
        if ri == POS0:
            off = qi
            break
    if off is None:
        continue
    base = r.query_sequence[off]
    if base not in ("A", "C"):
        continue
    rows.append({"base": base, "bq": int(r.query_qualities[off]), "mapq": int(r.mapping_quality),
                 "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                 "dup": r.is_duplicate,
                 "end_dist": min(off, len(r.query_sequence) - 1 - off),
                 "start": r.reference_start})
rows.sort(key=lambda x: (x["base"], -x["bq"]))
print(json.dumps(rows, indent=1))
