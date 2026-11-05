#!/usr/bin/env python
"""Quantify: does the C>T call depend on the forward-read alignment cliff at 95717650?

Buckets every primary non-dup read by (a) distance from variant to the read's
RIGHT aligned end (forward reads) and (b) base called. If the T count lives only in
reads truncated at the cliff (dR<=2), and all through-reading reads call C, the
variant is a boundary artifact.
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

chrom, pos1, ref, alt = "chr4", 95717649, "C", "T"
pos0 = pos1 - 1

def buckets(bam, label):
    print(f"===== {label} =====")
    by_dr = collections.Counter(); by_dl = collections.Counter()
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            rstart, rend = aln.reference_start, aln.reference_end
            dL = pos1 - rstart
            dR = (rend - pos1) if rend else None
            rows.append(dict(strand="-" if aln.is_reverse else "+", base=base, bq=bq,
                             mapq=int(aln.mapping_quality), nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                             dL=dL, dR=dR, len=aln.query_length, name=aln.query_name,
                             cigar=aln.cigarstring))
        break

    fwd = [r for r in rows if r["strand"] == "+"]
    rev = [r for r in rows if r["strand"] == "-"]
    print(f"reads={len(rows)} fwd={len(fwd)} rev={len(rev)}")
    # Distribution of forward-read aligned END distance to variant
    hist = collections.Counter()
    for r in fwd:
        d = r["dR"]
        hist[d] += 1
    print("fwd dR histogram (reads whose aligned end is dR bp right of variant):")
    print({k: hist[k] for k in sorted(hist) if k is not None})
    print("\nforward reads: (end-distance bucket, base) -> count")
    def bucket_fwd(r):
        if r["dR"] is None: return "none"
        if r["dR"] <= 2: return "cliff<=2"
        if r["dR"] <= 10: return "mid<=10"
        return "through>10"
    tab = collections.Counter((bucket_fwd(r), r["base"]) for r in fwd)
    print(tab)
    print("\nREVERSE reads: (left-end-distance bucket, base) -> count")
    def bucket_rev(r):
        if r["dL"] is None: return "none"
        if r["dL"] <= 2: return "cliff<=2"
        if r["dL"] <= 10: return "mid<=10"
        return "through>10"
    tab3 = collections.Counter((bucket_rev(r), r["base"]) for r in rev)
    print(tab3)
    print("\nCLIFF forward reads (dR<=2) full rows:")
    for r in fwd:
        if r["dR"] is not None and r["dR"] <= 2:
            print("  ", r["name"][-12:], r["strand"], r["base"], "bq", r["bq"], "nm", r["nm"], "len", r["len"], "dL", r["dL"], "dR", r["dR"], r["cigar"])
    indel_reads = [r for r in rows if r["cigar"] and any(o != 0 for o, l in parse(r["cigar"]))]
    print(f"\nreads with indel in CIGAR: {len(indel_reads)}")
    for r in indel_reads[:10]:
        print("  ", r["name"][:20], r["strand"], r["cigar"], "base", r["base"])

    print("\nALT reads full detail:")
    for r in rows:
        if r["base"] == alt:
            print(r)

def parse(c):
    import re
    return [(int(n), ch) for n, ch in re.findall(r"(\d+)([MIDNSHP=X])", c)]

for openf, lab in ((bam_access.open_tumor, "TUMOR"), (bam_access.open_normal, "NORMAL")):
    bam = openf()
    buckets(bam, lab)
    bam.close()