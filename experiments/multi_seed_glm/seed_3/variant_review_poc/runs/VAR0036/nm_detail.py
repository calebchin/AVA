#!/usr/bin/env python3
# Where do the extra mismatches on alt-reads of VAR0036 fall? Randomly spread = noisy read;
# clustered/consistent = systematic error; also compare mismatch profile of ref reads.
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS, REF, ALT = "chr3", 67167174, "C", "A"
P0 = POS - 1

bf = bam_access.open_tumor()
reads = [r for r in bf.fetch(CHROM, P0, P0 + 1)
         if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]

report = {"alt_reads": [], "ref_read_mismatch_summary": [], "ref_mismatch_offset_hist": collections.Counter()}
for r in reads:
    pairs = p = r.get_aligned_pairs(matches_only=True)
    mm = []
    for qp, rp in p:
        if r.query_qualities[qp] is None:
            continue
        alt = r.query_sequence[qp]
        if alt != REF and alt != ALT:
            pass
    # full mismatch list against reference (we don't have ref seq unless we count every base vs ref);
    # instead: count non-consensus bases per read assuming REF is reference at POS and take
    # mismatches reported by NM minus 1 (minus the variant itself) for alt reads.
    if r.query_sequence is None:
        continue
    # find base at P0
    qpos = None
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == P0:
            qpos = qp
            break
    base = r.query_sequence[qpos] if qpos is not None else None
    nm = r.get_tag("NM") if r.has_tag("NM") else None
    entry = {"qstart": r.reference_start, "dup": r.is_duplicate, "base": base, "nm": nm,
             "mapq": r.mapping_quality, "strand": "-" if r.is_reverse else "+"}
    if base == ALT:
        report["alt_reads"].append(entry)
    elif base == REF:
        if nm and nm > 0:
            report["ref_read_mismatch_summary"].append({"qstart": r.reference_start, "nm": nm, "strand": "-" if r.is_reverse else "+"})

bf.close()
# histogram of NM values
print(json.dumps(report, indent=2))