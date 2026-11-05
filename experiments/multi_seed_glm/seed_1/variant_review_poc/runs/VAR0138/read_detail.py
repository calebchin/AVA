#!/usr/bin/env python
"""Direct per-read base check at offsets -12..+4 for the tumor alt read with the
apparent extra -8 discrepancy, plus who carries the C at -8 and the single G at -2."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr14", 22253327
bam = bam_access.open_tumor()
for a in bam.fetch(CHROM, POS0 - 12, POS0 + 5):
    if a.is_secondary or a.is_supplementary or a.is_duplicate or a.query_sequence is None:
        continue
    rp = a.get_reference_positions(full_length=False)
    # map ref pos -> q index
    idx = {}
    for q, r in enumerate(a.get_reference_positions(full_length=True)):
        if r is not None:
            idx[r] = q
    if POS0 not in idx:
        continue
    b0 = a.query_sequence[idx[POS0]].upper()
    tag = "ALT" if b0 == "A" else "ref"
    if tag == "ref" and a.query_name != "K00139:315:HKKFGBBXX:5:1116:22152:21762":
        continue
    off_bases = " ".join(
        (f"{o:+d}:{a.query_sequence[idx[POS0+o]].upper()}({a.query_qualities[idx[POS0+o]]})"
         if POS0 + o in idx else f"{o:+d}:.-")
        for o in range(-12, 5))
    nm = a.get_tag("NM") if a.has_tag("NM") else None
    print(f"{tag} {a.query_name} NM={nm} cigar={a.cigarstring} : {off_bases}")
bam.close()

# who has C at -8 and G at -2?
bam = bam_access.open_tumor()
for p_off, want in ((-8, "C"), (-2, "G")):
    holders = []
    for col in bam.pileup(CHROM, POS0 + p_off, POS0 + p_off + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=True):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            if pr.query_position is not None and a.query_sequence is not None:
                b = a.query_sequence[pr.query_position].upper()
                if b == want:
                    bq = a.query_qualities[pr.query_position] if a.query_qualities is not None else -1
                    b0off = "n/a"
                    holders.append((a.query_name, bq))
    print(f"off {p_off:+d} count={len(holders)} holders={holders}")
bam.close()