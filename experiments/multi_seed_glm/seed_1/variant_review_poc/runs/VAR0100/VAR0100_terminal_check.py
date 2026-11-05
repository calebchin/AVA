#!/usr/bin/env python
"""Terminal-sequence check for VAR0100.
1) Site reads: correct histograms of reference_end / reference_start (one count per read).
2) For all reads terminating at 4764299: last 20 bases of the read (as aligned, i.e.
   reverse-complemented for reverse reads), base qualities, to look for a poly-G tail.
3) Global: fraction of G among bases at position -7 from end vs elsewhere, in window reads
   (poly-G instrument artifact check).
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr16", 4764292, "A", "G"
POS0 = POS1 - 1


def site_reads(bam):
    seen = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            key = (a.query_name, a.reference_start, a.flag)
            if key in seen or a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            seen[key] = pr
    return seen


def hist(vals):
    return sorted(collections.Counter(vals).items())


def main():
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        sr = site_reads(bam)
        rows = []
        for key, pr in sr.items():
            a, q = pr.alignment, pr.query_position
            b = a.query_sequence[q].upper()
            bq = int(a.query_qualities[q])
            rows.append(dict(
                name=a.query_name, base=b, bq=bq, mapq=int(a.mapping_quality),
                strand=("-" if a.is_reverse else "+"),
                start=int(a.reference_start), end=int(a.reference_end), flag=a.flag,
                offset=q, qlen=a.query_length,
                tail20=(a.query_sequence[-20:] if not a.is_reverse
                        else a.query_sequence[:20][::-1]),
                tail20_bq=(list(a.query_qualities[-20:]) if not a.is_reverse
                           else list(a.query_qualities[:20])[::-1])))
        out[tag + "_site_reads"] = rows
        out[tag + "_end_hist"] = hist(r["end"] for r in rows)
        out[tag + "_start_hist"] = hist(r["start"] for r in rows)
        # base composition by distance-to-3'-end among forward reads in a window
        comp = collections.defaultdict(collections.Counter)
        for col in bam.pileup(CHROM, POS0 - 30, POS0 + 1, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                a = pr.alignment
                if a.is_reverse or a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                if pr.query_position is None:
                    continue
                qlen = a.query_length
                d = qlen - 1 - pr.query_position
                if d <= 15:
                    comp[d][a.query_sequence[pr.query_position].upper()] += 1
        out[tag + "_base_by_dist_to_3end_fwd_reads"] = {
            str(d): dict(c) for d, c in sorted(comp.items())}
        # same window, ref vs nonref at variant: reads terminating at 4764299 bases near end
        ends = [r for r in rows if r["end"] == POS1 + 7]
        out[tag + "_reads_ending_4764299_seq"] = ends
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0100/terminal_check.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items()}, indent=2))


if __name__ == "__main__":
    main()