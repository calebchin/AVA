#!/usr/bin/env python
"""Custom read-level dig for VAR0255 chr7:151467026 G>A.

Adds to the stock extractor:
  * template structure of the alt reads (are pairs doubly represented at the locus?)
  * per-read qpos/qlen: where in the read (orientation-aware) the alt base sits
  * reference context via consensus of reads ±15bp, per-strand non-ref counts per position
  * calibration: mate-overlap and strand rates for ref reads
Reads ONLY the two alignment files via bam_access. No labels/annotations.
"""
import json, os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr7", 151467026
POS0 = POS1 - 1
WIN = 15
REF, ALT = "G", "A"
PAIR_FETCH = 400  # template region half-width for mate retrieval


def gather(bam, lo, hi):
    """all primary reads overlapping [lo,hi] grouped by query_name."""
    by_name = collections.defaultdict(list)
    for aln in bam.fetch(CHROM, lo, hi + 1):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        by_name[aln.query_name].append(aln)
    return by_name


def read_base_at(aln, p0):
    positions = aln.get_reference_positions(full_length=True)
    q = positions.index(p0) if p0 in positions else None
    if q is None or aln.query_sequence is None:
        return None
    b = aln.query_sequence[q].upper()
    bq = int(aln.query_qualities[q]) if aln.query_qualities else None
    # orientation-aware distances within original read (pre-RC): if reverse, original
    # read positions = qlen-1-qpos
    qlen = aln.query_length or len(aln.query_sequence)
    opos = (qlen - 1 - q) if aln.is_reverse else q
    dist5 = opos          # distance from original 5' end
    dist3 = qlen - 1 - opos
    ctx = aln.query_sequence[max(0, q - 3): q + 4]
    return dict(base=b, bq=bq, qpos=q, qlen=qlen, dist5=dist5, dist3=dist3,
                gdist_left=q, gdist_right=(aln.reference_end - 1 - p0), ctx=ctx)


def main():
    out = {}
    for label in ("tumor", "normal"):
        bam = bam_access.open_tumor() if label == "tumor" else bam_access.open_normal()
        by_name = gather(bam, POS0 - PAIR_FETCH, POS0 + PAIR_FETCH)

        covering = {}
        for name, segs in by_name.items():
            for aln in segs:
                if aln.reference_start <= POS0 < (aln.reference_end or 0) + 1:
                    rb = read_base_at(aln, POS0)
                    if rb:
                        covering[name] = dict(aln_info=aln.to_string().split("\t")[0:10], rb=rb,
                                              is_rev=aln.is_reverse, start=aln.reference_start,
                                              end=aln.reference_end, mate_start=aln.next_reference_start,
                                              mapq=aln.mapping_quality)
        alt_r = {n: r for n, r in covering.items() if r["rb"]["base"] == ALT}
        ref_r = {n: r for n, r in covering.items() if r["rb"]["base"] == REF}

        def template_summary(coverage, group_label):
            tstats = []
            for n, r in sorted(coverage.items()):
                segs = by_name[n]
                n_mates_covering = 0
                mate_bases = []
                for aln in segs:
                    if aln.reference_start <= POS0 < (aln.reference_end or 0) + 1:
                        rb = read_base_at(aln, POS0)
                        if rb:
                            n_mates_covering += 1
                            mate_bases.append(("rev" if aln.is_reverse else "fwd", rb["base"], rb["bq"], rb["ctx"]))
                tstats.append(dict(name=n, n_cov_in_template=len(segs),
                                   n_mates_covering=n_mates_covering, mate_bases=mate_bases,
                                   rb=r["rb"], is_rev=r["is_rev"], start=r["start"],
                                   mate_start=r["mate_start"], mapq=r["mapq"]))
            return tstats

        # window: per-position counts by strand, ±WIN
        win = []
        for p in range(POS0 - WIN, POS0 + WIN + 1):
            c = dict(cov=0, A=0, g=0, a_fwd=0, a_rev=0, other=0)
            for name, segs in by_name.items():
                for aln in segs:
                    rb = read_base_at(aln, p)
                    if rb:
                        c["cov"] += 1
                        if rb["base"] == "A":
                            c["A"] += 1
                            c["a_rev" if aln.is_reverse else "a_fwd"] += 1
                        elif rb["base"] == "G":
                            c["g"] += 1
                        else:
                            c["other"] += 1
            win.append(dict(pos=p + 1, cov=c["cov"], nG=c["g"], nA=c["A"],
                            A_fwd=c["a_fwd"], A_rev=c["a_rev"], nOther=c["other"]))

        out[label] = dict(
            n_templates_in_window=len(by_name), n_covering=len(covering),
            n_alt=len(alt_r), n_ref=len(ref_r),
            alt_templates=template_summary(alt_r, "alt"),
            window=win,
        )
        # calibration of mate overlap among ref reads
        double = 0
        for n, r in ref_r.items():
            ncov = sum(1 for aln in by_name[n]
                       if aln.reference_start <= POS0 < (aln.reference_end or 0) + 1)
            if ncov >= 2:
                double += 1
        out[label]["ref_templates_with_both_mates_covering"] = double
        # alt read start positions vs mate_start for orientation sanity
        bam.close()
    dst = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0255_extra.json")
    with open(dst, "w") as fh:
        json.dump(out, fh, indent=2)
    print("wrote", dst)


if __name__ == "__main__":
    main()