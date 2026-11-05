#!/usr/bin/env python
"""Follow-up checks for VAR0323: (1) mate alignments of the 3 alt reads --
do the mates cover the locus and agree? (2) per-column minor-allele carriers in
a +/-60bp window in tumor and normal (context / contamination signal)."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr11", 64774081
POS0 = POS - 1
ALT_READ_NAMES = {
    "K00139:315:HKKFGBBXX:3:2116:13504:47676",
    "K00139:315:HKKFGBBXX:5:1111:19077:10669",
    "K00139:315:HKKFGBBXX:5:1105:31328:43175",
}


def column_counts(bam, pos0):
    c = collections.Counter()
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            q = pr.query_position
            if q is None:
                continue
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            c[aln.query_sequence[q].upper()] += 1
    return dict(c)


def main():
    out = {}
    for sample, bam in (("tumor", bam_access.open_tumor()),
                        ("normal", bam_access.open_normal())):
        colinfo = {}
        for d in range(-10, 11):
            p0 = POS0 + d
            cnt = column_counts(bam, p0)
            if len(cnt) > 1 or (d == 0):
                colinfo[p0 + 1] = cnt
        out[sample + "_columns"] = colinfo

    # mates of alt reads (tumor)
    bt = bam_access.open_tumor()
    mates = []
    for seg in bt.fetch(CHROM, POS0 - 300, POS0 + 300):
        if seg.query_name in ALT_READ_NAMES and (seg.reference_start + 1 + seg.query_length < POS
                                                 or seg.reference_start + 1 > POS + 10):
            mates.append(dict(read=seg.query_name, start=seg.reference_start + 1,
                              cigar=seg.cigarstring, mapq=seg.mapping_quality,
                              strand=("-" if seg.is_reverse else "+"),
                              covers_site=(seg.reference_start <= POS0 < seg.reference_start + (seg.query_length or 0)),
                              nm=(int(seg.get_tag("NM")) if seg.has_tag("NM") else None)))
    bt.close()
    out["mates_far_from_site"] = mates
    print(json.dumps(out, indent=2, default=int))


if __name__ == "__main__":
    main()