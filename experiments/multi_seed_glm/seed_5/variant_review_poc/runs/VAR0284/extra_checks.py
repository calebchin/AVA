"""Extra read-level checks for VAR0284 chr2:42934941 C>A. Scratch script (my own dir)."""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS0 = "chr2", 42934940  # 0-based
REF, ALT = "C", "A"

def site_base(read):
    """Return (base, bq) at the locus from this read's own alignment, or None."""
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == POS0:
            b = read.query_sequence[qpos]
            q = read.query_qualities[qpos]
            return (b, q)
    return None

def show(sample, handle):
    print(f"===== {sample} =====")
    reads = [r for r in handle.fetch(CHROM, POS0 - 5, POS0 + 6)]
    print("reads overlapping locus:", len(reads))
    mate_info = {}
    alt_names = []
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        sb = site_base(r)
        if sb is None:
            continue
        base, bq = sb
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        md = r.get_tag("MD") if r.has_tag("MD") else None
        print(f"  {r.query_name} strand={'+/-'[r.is_reverse]} base={base} bq={bq} mapq={r.mapping_quality} "
              f"NM={nm} MD={md} start={r.reference_start} cigar={r.cigarstring} "
              f"dup={r.is_duplicate} prop={r.is_proper_pair} mate_ref={r.next_reference_name}:{r.next_reference_start + 1}")
        if base == ALT:
            alt_names.append(r.query_name)
        mate_info[r.query_name] = (r.next_reference_start, r.is_reverse)
    # Now examine mates of alt reads
    print("----- mates of alt reads -----")
    for name in alt_names:
        src = next((r for r in reads if r.query_name == name and not r.is_secondary and not r.is_supplementary))
        try:
            mate = handle.mate(src)
        except Exception as e:
            print(f"  {name}: mate lookup failed: {e}")
            continue
        sb = site_base(mate)
        print(f"  mate of {name}: strand={'+/-'[mate.is_reverse]} base_at_locus={sb} ref_start={mate.reference_start + 1} "
              f"unmapped={mate.is_unmapped} NM={mate.get_tag('NM') if not mate.is_unmapped and mate.has_tag('NM') else None}")
    return reads

tumor_reads = show("TUMOR", open_tumor())
normal_reads = show("NORMAL", open_normal())

# Normal: list any non-ref base at locus with BQ
print("----- normal non-ref reads at locus -----")
for r in normal_reads:
    if r.is_secondary or r.is_supplementary:
        continue
    sb = site_base(r)
    if sb and sb[0] not in (REF,):
        print(f"  {r.query_name} base={sb[0]} bq={sb[1]} strand={'+/-'[r.is_reverse]} mapq={r.mapping_quality}")