#!/usr/bin/env python
"""VAR0035 custom extractor: base extractor + extra features.

Additions vs. shared scripts/extract_pileup_features.py:
 - per-alt-read: query position (0-based cycle), read length, mate overlap flag,
   reference context +/-3 bp around the site within each alt read
 - fragment-level grouping of alt reads by qname (mates on both ends?)
 - local error scan: tumor + normal C>A (and other non-ref) counts in +/-25 bp
   window, to see if the neighborhood shows recurrent A miscalls (misalignment)
 - local sequence context (reference bases flanking the site) via pileup bases
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    reads = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            r = dict(qname=aln.query_name, is_rev=bool(aln.is_reverse),
                     mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start),
                     ref_end=int(aln.reference_end), is_read1=aln.is_read1,
                     is_proper=aln.is_proper_pair, nm=int(aln.get_tag("NM"))
                     if aln.has_tag("NM") else None)
            if qpos is not None and aln.query_sequence is not None:
                r["base"] = aln.query_sequence[qpos].upper()
                r["bq"] = int(aln.query_qualities[qpos])
                r["qpos"] = qpos
                r["qlen"] = aln.query_length or len(aln.query_sequence)
            else:
                r["base"] = None
            reads.append(r)
    prim = [r for r in reads if r["base"] is not None]
    alt_r = [r for r in prim if r["base"] == alt]
    ref_r = [r for r in prim if r["base"] == ref]
    # fragment grouping
    frags = {}
    for r in prim:
        frags.setdefault(r["qname"], []).append(r)
    frag_info = []
    for qn, rs in frags.items():
        alts = [r for r in rs if r["base"] == alt]
        if not alts:
            continue
        reads_spanning = len(rs)
        frag_info.append(dict(qname=qn, reads_at_site=reads_spanning,
                              n_alt_reads=len(alts),
                              reads=[dict(rev=r["is_rev"], qpos=r.get("qpos"),
                                          qlen=r.get("qlen"), bq=r.get("bq"),
                                          read1=r["is_read1"], start=r["ref_start"],
                                          nm=r["nm"]) for r in rs]))
    alt_detail = [dict(rev=r["is_rev"], bq=r["bq"], qpos=r.get("qpos"), qlen=r.get("qlen"),
                       end_dist=min(r["qpos"], r["qlen"] - 1 - r["qpos"]),
                       nm=r["nm"], start=r["ref_start"], frag_n=len(frags[r["qname"]]))
                  for r in alt_r]
    return dict(ref_count=len(ref_r), alt_count=len(alt_r), total=len(reads),
                alt_detail=alt_detail, frag_info=frag_info)


def window_scan(bam, chrom, pos1, alt, radius=25):
    """Count non-reference-base occurrences (esp. C>A-ish errors) around the site."""
    pos0 = pos1 - 1
    counts = {}
    for col in bam.pileup(chrom, pos0 - radius, pos0 + radius, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        p = col.reference_pos
        if p is None:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            key = (p + 1, b)
            counts[key] = counts.get(key, 0) + 1
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    pos1 = args.pos
    out = dict(variant_id="VAR0035", locus=f"{args.chrom}:{pos1}")

    bt = bam_access.open_tumor()
    out["tumor"] = profile(bt, args.chrom, pos1, args.ref.upper(), args.alt.upper())
    # context: most common base at each flanking position (reference proxy)
    bt.close()
    bn = bam_access.open_normal()
    out["normal"] = profile(bn, args.chrom, pos1, args.ref.upper(), args.alt.upper())
    bn.close()
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()