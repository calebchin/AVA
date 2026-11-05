"""Custom probe for VAR0135 chr20:47367694 A>C.
Differences from the shared extractor:
  - prints the full aligned sequence context of every read overlapping the site,
    highlighting the base at the candidate position, so mismatches / homopolymer /
    low-BQ context around it are visible
  - reports each read's mismatches (MD tag) near the variant base
  - widens the window to +-10bp to look for neighboring alt signal
"""
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr20", 47367694, "A", "C"
POS0 = POS - 1

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=" * 70)
    print(name)
    baseq0, baseq1 = fh.get_index_statistics() if False else (None, None)
    for pileupcol in fh.pileup(CHROM, POS0 - 10, POS0 + 10, truncate=False, stepper="nofilter",
                               min_base_quality=0, max_depth=100000):
        if pileupcol.reference_pos != POS0:
            continue
        for pr in pileupcol.pileups:
            read = pr.alignment
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.reference_start is None:
                continue
            # index in query of the variant base
            qi = pr.query_position
            if qi is None:
                continue
            qual = read.query_qualities
            seq = read.query_sequence
            ctx = seq[max(0, qi - 5):qi + 6]
            mq = read.mapping_quality
            bq = qual[qi]
            nm = read.get_tag("NM") if read.has_tag("NM") else None
            md = read.get_tag("MD") if read.has_tag("MD") else None
            is_alt = (b := seq[qi]) == ALT
            is_ref = b == REF
            flag = "ALT" if is_alt else ("ref" if is_ref else f"other({b})")
            # distance to ends in aligned coords
            d_left = qi
            d_right = (len(seq) - 1) - qi
            print(f"{flag:9s} {name} strand={'+' if not read.is_reverse else '-'} "
                  f"MQ={mq:3d} BQ={bq:3d} endDist(L/R)={d_left}/{d_right} "
                  f"NM={nm} MD={md} start={read.reference_start + 1} "
                  f"dupscore={read.duplicate_or_duplicate if hasattr(read,'duplicate_or_duplicate') else read.is_duplicate} "
                  f"context={ctx}")
            if is_alt or bq < 20:
                print("    full read: ", seq)
                print("    full qual: ", "".join(chr(min(126, 33 + q)) for q in qual[:len(seq)]))
    fh.close()

print("=" * 70)
print("done")