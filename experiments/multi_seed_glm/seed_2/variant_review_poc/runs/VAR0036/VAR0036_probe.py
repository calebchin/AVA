import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr3", 67167174
POS0 = POS - 1
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}

bam = bam_access.open_tumor()
out = []
n = 0
for al in bam.fetch(CHROM, POS0, POS + 1):
    n += 1
    if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
        continue
    d = dict(zip([p[1] for p in al.get_aligned_pairs(matches_only=True) if p[1] is not None],
                 [p[0] for p in al.get_aligned_pairs(matches_only=True) if p[1] is not None]))
    if POS0 not in d:
        continue
    qpos = d[POS0]
    raw = al.query_sequence[qpos].upper()
    out.append({
        "rev": bool(al.is_reverse),
        "raw": raw,
        "comped": COMP[raw],
        "bq": int(al.query_qualities[qpos]),
        "nm": int(al.get_tag("NM")) if al.has_tag("NM") else None,
        "start": al.reference_start,
        "qlen": al.query_length,
        "cigar": al.cigarstring,
        "read": al.query_name,
    })
bam.close()
from collections import Counter
c = Counter((o["comped"], "-" if o["rev"] else "+") for o in out)
print("fetched:", n, "sites:", len(out))
print(Counter({f"{k[0]}_{k[1]}": v for k, v in c.items()}))
alts = [o for o in out if o["comped"] == "A"]
print(json.dumps(alts, indent=2))