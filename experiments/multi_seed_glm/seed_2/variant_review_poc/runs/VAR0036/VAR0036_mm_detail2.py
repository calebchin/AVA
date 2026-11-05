import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS = "chr3", 67167174
POS0 = POS - 1
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
bam = bam_access.open_tumor()
total = 0
alts = []
for al in bam.fetch(CHROM, POS0, POS + 1):
    total += 1
    if al.is_supplementary or al.is_secondary or al.is_duplicate or al.is_qcfail:
        continue
    pl = dict((r, q) for q, r in al.get_aligned_pairs(matches_only=True))
    if POS0 not in pl:
        continue
    qpos = pl[POS0]
    raw = al.query_sequence[qpos].upper()
    fwd = raw if not al.is_reverse else COMP[raw]
    if fwd == "A":
        rec = dict(read=al.query_name, strand="-" if al.is_reverse else "+",
                   bq=int(al.query_qualities[qpos]), nm=int(al.get_tag("NM")) if al.has_tag("NM") else None,
                   start=al.reference_start, qlen=al.query_length, cigar=al.cigarstring,
                   md=al.get_tag("MD") if al.has_tag("MD") else None)
        rec["obs_at_site_raw"] = raw
        alts.append(rec)
bam.close()
print("total fetched:", total)
print(json.dumps(alts, indent=2))
