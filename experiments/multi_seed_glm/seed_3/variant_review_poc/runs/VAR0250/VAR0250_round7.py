"""VAR0250 round 7: reconcile NM vs observed mismatches using MD tag / with_seq."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22192342, "A", "C"
p0 = POS - 1

tn = open_tumor()
names = ["K00139:315:HKKFGBBXX:5:2128:11109:21165",
         "K00139:315:HKKFGBBXX:7:1208:30394:23415"]
out = []
for rd in tn.fetch(CHROM, p0, p0 + 1):
    if rd.query_name not in names:
        continue
    md = rd.get_tag("MD") if rd.has_tag("MD") else None
    ws = [(refpos, rd.query_sequence[qpos], refb)
          for qpos, refpos, refb in rd.get_aligned_pairs(matches_only=True, with_seq=True)
          if refpos is not None and refb and rd.query_sequence[qpos].upper() != refb.upper()]
    out.append({"qname": rd.query_name[-12:], "MD": md, "nm": rd.get_tag("NM"),
                "mismatch_vs_ref_via_withseq": ws})
print(json.dumps(out, indent=1))