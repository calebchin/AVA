import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS = "chr3", 67167174
POS0 = POS - 1
bam = bam_access.open_tumor()
alt = []
n = 0
for al in bam.fetch(CHROM, POS0, POS + 1):
    n += 1
    if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
        continue
    pl = dict((r, q) for q, r in al.get_aligned_pairs(matches_only=True))
    if POS0 not in pl:
        continue
    qpos = pl[POS0]
    raw = al.query_sequence[qpos].upper()
    if al.is_reverse and raw == "T":
        alt.append({
            "read": al.query_name,
            "reverse": True,
            "raw_base": raw,
            "bq": int(al.query_qualities[qpos]),
            "nm": int(al.get_tag("NM")),
            "md": al.get_tag("MD") if al.has_tag("MD") else None,
            "start": al.reference_start,
            "qlen": al.query_length,
            "cigar": al.cigarstring,
        })
bam.close()
print("fetched", n)
print(json.dumps(alt, indent=2))
