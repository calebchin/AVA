#!/usr/bin/env python
"""End-position census around VAR0100: are read ends at 4764299 unusually common?
Also: strand breakdown of reads whose end cluster there, and ref reads with dist<=10
ending exactly there."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr16", 4764292, "A", "G"
POS0 = POS1 - 1


def end_census(bam, half=40, which="end"):
    """Census of reference_end (or reference_start) over reads overlapping [POS0-half, POS0+half]."""
    c_end = collections.Counter()
    c_start = collections.Counter()
    end_reads = []
    lo, hi = POS0 - half, POS0 + half + 1
    for col in bam.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            if lo <= a.reference_end - 1 <= hi:
                c_end[a.reference_end - 1 + 1] += 1   # 1-based end
            if lo <= a.reference_start <= hi:
                c_start[a.reference_start + 1] += 1
    return c_start, c_end


def ref_reads_ending_at(bam, end1):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            if pr.query_position is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            bq = int(a.query_qualities[pr.query_position])
            if (a.reference_end - 1 + 1) == end1:
                rows.append(dict(name=a.query_name, base=b, bq=bq, mapq=int(a.mapping_quality),
                                 strand=("-" if a.is_reverse else "+"),
                                 start=int(a.reference_start), end=int(a.reference_end)))
    return rows


def main():
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        c_start, c_end = end_census(bam)
        out[tag + "_start_hist_sample"] = sorted(c_start.items())[:80]
        out[tag + "_end_hist_sample"] = sorted(c_end.items())[:80]
        out[tag + "_end_hist_around_site"] = sorted(
            ((p, n) for p, n in c_end.items() if abs(p - POS1) <= 15))
        out[tag + "_reads_ending_4764299"] = ref_reads_ending_at(bam, 4764299)
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0100/end_census.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()