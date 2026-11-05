"""Follow-up checks for VAR0141:
1. NM distribution of REF reads vs ALT reads at the site (is NM>=1 unusual?)
2. Mate reads of the 3 alt fragments: do they cover the locus, and with which base?
3. Exact end-distance of alt reads in ref coordinates.
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS = "chr16", 1268483
POS0 = POS - 1

t = open_tumor()
reads = [r for r in t.fetch(CHROM, POS0, POS) if not r.is_unmapped]

ref_nm, alt_nm = collections.Counter(), collections.Counter()
for r in reads:
    if r.is_secondary or r.is_supplementary:
        continue
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    refpos = r.get_reference_positions(full_length=True)
    idx = refpos.index(POS0) if POS0 in refpos else None
    base = r.query_sequence[idx] if idx is not None else None
    if base == "A":
        alt_nm[nm] += 1
    else:
        ref_nm[nm] += 1
print("REF-read NM distribution:", dict(sorted(ref_nm.items())))
print("ALT-read NM distribution:", dict(sorted(alt_nm.items())))
tot_ref = sum(ref_nm.values())
print("frac ref NM>=1:", sum(v for k, v in ref_nm.items() if k and k >= 1) / tot_ref)

# alt read end distances in REF-space
print("\nAlt reads ref-space end distances:")
for r in reads:
    if r.is_secondary or r.is_supplementary:
        continue
    refpos = r.get_reference_positions(full_length=True)
    if POS0 in refpos and r.query_sequence[refpos.index(POSO := POS0)] == "A":
        left = POS0 - r.reference_start
        right = r.reference_end - 1 - POS0
        print(f"  {r.query_name} span {r.reference_start}-{r.reference_end} cigar {r.cigarstring} "
              f"ref_dist_left={left} ref_dist_right={right} NM={r.get_tag('NM') if r.has_tag('NM') else None} "
              f"MQ={r.mapping_quality}")

# mates of the alt fragments
print("\nMate/other-segment records of alt fragments:")
alt_names = set()
for r in reads:
    if r.is_secondary or r.is_supplementary:
        continue
    rp = r.get_reference_positions(full_length=True)
    if POS0 in rp and r.query_sequence[rp.index(POS0)] == "A":
        alt_names.add(r.query_name)
nearby = {r.query_name: r for r in t.fetch(CHROM, POS0 - 3000, POS + 3000)
          if not r.is_secondary and not r.is_supplementary}
for name in sorted(alt_names):
    r = nearby.get(name)
    if r is None:
        print(name, "-> no segment record within +/-3kb of the locus")
        continue
    rp = r.get_reference_positions(full_length=True)
    covers = POS0 in rp
    base = r.query_sequence[rp.index(POS0)] if covers else "."
    print(f"  {name}: start={r.reference_start} end={r.reference_end} reverse={r.is_reverse} "
          f"covers_locus={covers} base={base} MQ={r.mapping_quality}")