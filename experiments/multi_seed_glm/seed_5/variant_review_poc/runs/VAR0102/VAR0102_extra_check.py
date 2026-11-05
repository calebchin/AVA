"""Custom supplementary feature pass for VAR0102 (chr6:155085331 G>A).

Independent of the shared extractor: opens both BAMs via bam_access and, at the
variant position, records per-read base, BQ, MQ, strand, NM tag, fragment start,
local 5bp context and indel-offset flags for tumor and normal.
Writes VAR0102/extra_check.json and prints a short summary.
"""
import json
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr6", 155085331
extra = {"tumor": [], "normal": []}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    for pileup_col in f.pileup(
        CHROM, POS - 1, POS, truncate=True, stepper="nofilter", max_depth=200
    ):
        for al in pileup_col.pileups:
            if not al.alignment.query_sequence:
                continue
            qp = al.query_position
            rec = {
                "name": al.alignment.query_name,
                "base": al.alignment.query_sequence[qp] if qp is not None else None,
                "bq": al.alignment.query_qualities[qp] if qp is not None else None,
                "mq": al.alignment.mapping_quality,
                "strand": "+" if not al.alignment.is_reverse else "-",
                "nm": al.alignment.get_tag("NM") if al.alignment.has_tag("NM") else None,
                "start": al.alignment.reference_start + 1,
                "flank_ctx": al.alignment.query_sequence[max(0, qp - 2) : qp + 3] if qp is not None else None,
                "indel_near": abs(al.indel) if hasattr(al, "indel") else 0,
            }
            extra[name].append(rec)
    f.close()

with open("VAR0102_extra_check.json", "w") as fh:
    json.dump(extra, fh)

for name in ("tumor", "normal"):
    alts = [r for r in extra[name] if r["base"] == "A"]
    print(f"--- {name}: n={len(extra[name])}, alt(A)={len(alts)}")
    for r in alts[:12]:
        print({k: r[k] for k in ("strand", "bq", "mq", "nm", "start", "flank_ctx", "indel_near")})