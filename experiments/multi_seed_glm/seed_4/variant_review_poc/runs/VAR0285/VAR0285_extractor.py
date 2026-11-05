"""Custom probe for VAR0285: characterize the NM=2 alt reads' extra mismatches.

Uses the shared read-only bam_access helper. Prints, per alt read, every
mismatch position relative to the reference (via get_aligned_pairs with_seq),
so we can see whether the extra mismatch on the two NM=2 reads is a genuine
neighboring variant or a read-end/mapping artifact. Read-only; writes nothing."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from collections import Counter
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 45648588, "G", "A"  # 1-based
P0 = POS - 1

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"== {name} ==")
    alt_nmm2 = 0
    extra_mm_pos = Counter()
    base_at_locus = Counter()
    for r in fh.fetch(CHROM, P0 - 100, P0 + 100):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start <= P0 < r.reference_end):
            continue
        seq, quals = r.query_sequence, r.query_qualities
        locus_base, locus_bq = None, None
        mismatches = []  # (pos1based, refbase, readbase, bq)
        for rq, p, refb in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if refb is None or refb == "N":
                continue
            rb = seq[rq].upper()
            if rb.upper() != refb.upper():
                mismatches.append((p + 1, refb.upper(), rb.upper(), quals[rq]))
            if p == P0:
                locus_base, locus_bq = rb, quals[rq]
        if locus_base is None:
            continue
        base_at_locus[locus_base] += 1
        if locus_base == ALT and r.get_tag("NM") if False else False:
            pass
        if locus_base == ALT:
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            if nm is not None and nm >= 2:
                alt_nmm2 += 1
                for (p1, refb, readb, bq) in mismatches:
                    if p1 != POS:
                        extra_mm_pos[(p1, refb, readb)] += 1
                print(f"  alt read NM={nm}: start={r.reference_start+1} end={r.reference_end} "
                      f"strand={'+' if not r.is_reverse else '-'} mismatches(excluding locus)={mismatches}")
    print(f"  {name}: bases at locus={dict(base_at_locus)}  alt_reads_with_NM>=2={alt_nmm2}")
    if extra_mm_pos:
        print(f"  extra-mismatch positions (alt reads only): {dict(extra_mm_pos)}")
fh_t = None