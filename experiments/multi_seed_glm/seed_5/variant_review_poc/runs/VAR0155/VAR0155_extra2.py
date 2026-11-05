"""Follow-up: reference context, MD mismatch positions on alt reads, R1/R2 composition."""
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0, REF, ALT = "chr5", 30647180 - 1, "C", "A"

# reconstruct reference context from a well-aligned ref read covering the site
f = open_tumor()
for read in f.fetch(CHROM, POS0 - 60, POS0 + 60):
    if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
        continue
    pos = read.get_reference_positions()
    if (POS0 - 30) in pos and (POS0 + 30) in pos:
        s = read.query_sequence
        ctx = s[pos.index(POS0 - 30):pos.index(POS0 + 30) + 1]
        # reverse-complement if the read is reverse-stranded (query_sequence is in ref orientation already for pysam)
        print("CONTEXT from read, ref-orientation, -30..+30:", ctx)
        print("  base at site:", s[pos.index(POS0)], "strand:", "-" if read.is_reverse else "+")
        break
else:
    print("no single read spanning the full window")
f.close()

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    f = opener()
    r1 = r2 = 0
    alt_rows = []
    for read in f.fetch(CHROM, POS0 - 60, POS0 + 60):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        pos = read.get_reference_positions()
        if POS0 not in pos:
            continue
        base = read.query_sequence[pos.index(POS0)]
        if read.is_read1:
            r1 += 1
        elif read.is_read2:
            r2 += 1
        if read.is_reverse is False:  # fwd strand reads - count base
            pass
        if base == ALT:
            md = read.get_tag("MD") if read.has_tag("MD") else None
            cigar = read.cigarstring
            alt_rows.append({
                "strand": "-" if read.is_reverse else "+", "r1": read.is_read1, "r2": read.is_read2,
                "readlen": read.query_length, "start": read.reference_start, "end": read.reference_end,
                "mate_start": read.next_reference_start, "mate_rev": read.mate_is_reverse,
                "md": md, "cigar": cigar,
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                "ins": read.get_tag("XI") if read.has_tag("XI") else None,
            })
    print(f"== {name} == R1={r1} R2={r2} (all reads spanning site)")
    for r in alt_rows:
        print("ALT:", r)
    f.close()