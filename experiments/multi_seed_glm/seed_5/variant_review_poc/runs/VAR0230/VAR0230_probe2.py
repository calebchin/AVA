#!/usr/bin/env python
"""VAR0230 probe 2: end-error baseline among ref reads, MD-tag mismatch
context around the locus, and how far each alt read extends past the site."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
from collections import Counter

CHROM, POS1 = "chr20", 13889232
POS0 = POS1 - 1

bam = bam_access.open_tumor()
alts, refs = [], []
for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        qpos = pr.query_position
        if qpos is None or a.query_sequence is None:
            continue
        base = a.query_sequence[qpos].upper()
        rec = dict(base=base, rev=a.is_reverse, r2=a.is_read2,
                   start=int(a.reference_start), end=int(a.reference_end or 0),
                   end_dist=None)
        if a.query_qualities is not None:
            rec["bq"] = int(a.query_qualities[qpos])
        qlen = a.query_length or len(a.query_sequence)
        rec["end_dist"] = min(qpos, qlen - 1 - qpos)
        try:
            rec["md"] = a.get_tag("MD")
            rec["nm"] = int(a.get_tag("NM"))
        except KeyError:
            pass
        rec["over_right"] = POS1 - int(a.reference_end or POS1)  # bp aligned past site
        (alts if base == "C" else refs).append(rec)

print("ALT reads: over_right bp beyond site:", [r["over_right"] for r in alts])
print("ALT read tails (start..end):", [(r['start'], r['end'], r['over_right']) for r in alts])
print("ALT MD tags:", [(r.get('md'), r.get('nm')) for r in alts])

# baseline: of ALL reads at the site, how many align only minimally past it?
print("REF reads: over_right<=3 count:", sum(1 for r in refs if r["over_right"] <= 3), "/", len(refs))
print("REF reads: over_right<=3 AND rev&r2:", sum(1 for r in refs if r["over_right"] <= 3 and r["rev"] and r["r2"]))
# end-error baseline: mismatches among ref reads near the end
nm_near = [r.get("nm") for r in refs if r["end_dist"] is not None and r["end_dist"] <= 5]
nm_all = [r.get("nm") for r in refs]
print("REF near-end NM:", Counter(nm_near))
print("REF overall NM:", Counter(nm_all))

# NORMAL: same geometry check for coverage on the strand that produced all tumor alts
nb = bam_access.open_normal()
ninfo = []
for col in nb.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None:
            continue
        qlen = a.query_length or len(a.query_sequence)
        qpos = pr.query_position
        ed = min(qpos, qlen - 1 - qpos)
        ninfo.append(dict(rev=a.is_reverse, r2=a.is_read2, ed=ed))
print("NORMAL reads:", len(ninfo), "rev/r2:", Counter((r["rev"], r["r2"]) for r in ninfo))
print("NORMAL rev&r2 within 5bp of end:", sum(1 for r in ninfo if r["rev"] and r["r2"] and r["ed"] <= 5),
      "of", sum(1 for r in ninfo if r["rev"] and r["r2"]))
