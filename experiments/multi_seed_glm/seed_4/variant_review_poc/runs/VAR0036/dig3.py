"""Debug: print exact per-read A-mismatch detail for reads covering the site."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, POS0 = "chr3", 67167174, 67167173
W = 100

bam = bam_access.open_tumor()
refseq = ["N"] * (2 * W + 1)
for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False,
                      stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    off = col.reference_pos - POS0 + W
    counts = collections.Counter()
    for pr in col.pileups:
        a = pr.alignment
        if pr.query_position is None or a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        counts[a.query_sequence[pr.query_position].upper()] += 1
    if 0 <= off < len(refseq) and counts:
        refseq[off] = counts.most_common(1)[0][0]
refseq = "".join(refseq)
print("consensus[95:106] =", refseq[95:106], "(site idx100)")
site_reads = []
for a in bam.fetch(CHROM, POS0, POS0 + 1):
    if a.is_secondary or a.is_supplementary:
        continue
    if any(op != 0 for op, l in (a.cigartuples or [])):
        continue
    rp = a.get_reference_positions()
    try:
        qi = rp.index(POS0)
    except ValueError:
        continue
    b = a.query_sequence[qi].upper()
    bq = int(a.query_qualities[qi])
    errs = []
    for j, pi in enumerate(rp):
        if POS0 - 20 <= pi <= POS0 + 20 and pi != POS0:
            qb = a.query_sequence[j].upper()
            rb = refseq[pi - POS0 + W]
            if qb != rb:
                errs.append(f"{pi+1}{rb}>{qb}(q{int(a.query_qualities[j])})")
    if b == "A":
        print(f"ALT read start={a.reference_start} bq={bq} OTHER_ERRORS={errs}")
    else:
        if errs:
            print(f"REF read start={a.reference_start} bq={bq} ERRORS={errs}")
bam.close()
print("--- normal alt-at-site reads: check same error-carrying reads absent (already known alt=0) ---")