"""VAR0013: raw MD / CIGAR for the 3 alt reads + their bases across 11556730-11556740"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor

IDX = 11556734
fh = open_tumor()
for r in fh.fetch("chr19", IDX, IDX + 1):
    vpos = None
    for qpos, refp in r.get_aligned_pairs():
        if refp == IDX:
            vpos = qpos
            break
    if vpos is None or r.query_sequence[vpos] != "C":
        continue
    print(r.query_name, "strand", "-" if r.is_reverse else "+", "start", r.reference_start, "cigar", r.cigarstring)
    print("  MD:", r.get_tag("MD") if r.has_tag("MD") else None,
          "NM:", r.get_tag("NM") if r.has_tag("NM") else None)
    # print every mismatched ref position per aligned pairs (needs ref; approximate via MD decode done right)
    print("  bases 11556728-11556742:",
          "".join(r.query_sequence[p] if p is not None else "-"
                  for qpos, p in [] ) if False else
          [(rp, r.query_sequence[q]) for q, rp in r.get_aligned_pairs(matches_only=True) if rp is not None and 11556728 <= rp + 1 <= 11556742])
fh.close()