import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from collections import Counter
from bam_access import open_tumor, open_normal

chrom, pos = "chr6", 122104207  # 0-based
window = 60

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    nm_ref = Counter()
    ref_bq_at_site = Counter()
    alt_bq_at_site = Counter()
    per_read = []
    for r in fh.fetch(chrom, pos - window, pos + window):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        positions = r.get_reference_positions()
        if pos not in positions:
            continue
        idx = positions.index(pos)
        base = seq[idx]
        q = int(quals[idx]) if quals is not None else -1
        nm = int(r.get_tag("NM")) if r.has_tag("NM") else -1
        per_read.append(base)
        if base == "T":
            nm_ref[nm] += 1
            ref_bq_at_site[q] += 1
        elif base == "G":
            alt_bq_at_site[q] += 1
            nm_ref[nm] += 0
    print(name, "bases:", Counter(per_read), "ref NM dist:", dict(sorted(nm_ref.items())),
          "refBQ:", dict(sorted(ref_bq_at_site.items())), "altBQ:", dict(sorted(alt_bq_at_site.items())))

# local sequence context around site (tumor file reference)
fh = open_tumor()
for ref in fh.fetch(chrom, pos - 5, pos + 6):
    print("ctx:", )
    break
try:
    refobj = fh.get_reference_sequence() if hasattr(fh, "get_reference_sequence") else None
except Exception as e:
    refobj = None
try:
    print("context:", fh.get_reference_sequence(chrom, pos - 5, pos + 6))
except Exception as e:
    print("context unavailable:", e)