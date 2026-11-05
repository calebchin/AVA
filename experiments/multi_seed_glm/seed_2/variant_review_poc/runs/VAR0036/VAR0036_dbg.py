import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS = "chr3", 67167174
POS0 = POS - 1
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
bam = bam_access.open_tumor()
rows = []
for al in bam.fetch(CHROM, POS0, POS + 1):
    if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
        continue
    pl = dict((r, q) for q, r in al.get_aligned_pairs(matches_only=True))
    at = pl.get(POS0)
    rows.append(dict(nm=(al.get_tag("NM") if al.has_tag("NM") else None),
                     rev=al.is_reverse, atsite=(al.query_sequence[at].upper() if at is not None else None),
                     cigar=al.cigarstring, start=al.reference_start, mapq=al.mapping_quality))
bam.close()
from collections import Counter
c = Counter()
for r in rows:
    at = r["atsite"]
    if at is None:
        c["no-coverage"] += 1; continue
    fwd = at if not r["rev"] else COMP[at]
    c[f"{fwd}_{'-' if r['rev'] else '+'}"] += 1
print(json.dumps(c, indent=2))
for r in rows:
    if r["atsite"] is not None and COMP.get(r["atsite"], "?") if False else False:
        pass
alt_rows = [r for r in rows if r["atsite"] is not None and ((COMP[r["atsite"]] if r["rev"] else r["atsite"]) == "A")]
print(json.dumps(alt_rows, indent=2))
