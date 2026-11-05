#!/usr/bin/env python
"""VAR0200 custom evidence pass (copy of shared extractor + extra read-level views).

Extra relative to the shared script:
 1. window mismatch/non-ref profile (tumor + normal) +/-60bp: per-cycle and per-base
    non-ref rates split by strand, to spot a local misalignment / sequencing artifact.
 2. full detail table for alt reads: qname, cigar, mate position, fragment id,
    template length, whether same-start reads are mates of the same fragment.
 3. reference sequence context +/-10bp (from the reads themselves).
 4. normal pileup scanned at any base in the window (not just the alt position).
 5. counts of reads whose alt base sits at the same query cycle (= possible
    sequencing-cycle error signature).
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

W = 60  # window half-width


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def window_profile(bam, chrom, pos0):
    """Per base in window: fwd/rev depth and non-ref count; plus low-VAF candidate bases."""
    sites = {}
    nreads = []
    for col in bam.pileup(chrom, pos0 - W, pos0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=100_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p is None or p < pos0 - W or p > pos0 + W:
            continue
        d_f = d_r = a_f = a_r = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            rev = aln.is_reverse
            # reference base unknown to us; treat most common as ref proxy via consensus
            d = d_f if not rev else d_r
            if base != "N":
                d_f += 1 if not rev else 0
                d_r += 1 if rev else 0
            nreads.append((p, base, aln.query_qualities[qpos] if aln.query_qualities else None,
                           rev, aln.mapping_quality, aln.query_name, qpos,
                           int(aln.reference_start), aln.cigarstring))
        sites[p] = dict(pos0=p, depth_f=d_f, depth_r=d_r)
    # consensus = majority base per site (approximate), then count non-consensus
    return sites, nreads


def read_window_seqs(bam, chrom, pos0, half=W, names=None, only_fwd=None):
    """Return raw bases around pos0 for every primary read covering, keyed by read."""
    out = []
    for col in bam.pileup(chrom, pos0 - half, pos0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=100_000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        if p is None or not (pos0 - half <= p <= pos0 + half):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            out.append(dict(refpos=p, qname=aln.query_name, rev=aln.is_reverse,
                            base=aln.query_sequence[qpos].upper(),
                            qpos=qpos, mapq=aln.mapping_quality,
                            ref_start=int(aln.reference_start),
                            cig=aln.cigarstring,
                            mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                            tlen=int(aln.template_length)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default="CUSTOM")
    a = ap.parse_args()
    pos0 = a.pos - 1
    ref, alt = a.ref.upper(), a.alt.upper()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}")

    for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        cells = read_window_seqs(bam, a.chrom, pos0, half=W)
        bam.close()
        # per-read window base strings
        by_read = {}
        for c in cells:
            e = by_read.setdefault(c["qname"], dict(rev=c["rev"], mapq=c["mapq"],
                                                    ref_start=c["ref_start"],
                                                    cig=c["cig"], mate_start=c["mate_start"],
                                                    tlen=c["tlen"], bases={}))
            e["bases"][c["refpos"]] = c["base"]
        read_rows = []
        for qn, e in sorted(by_read.items()):
            miss = sorted(rp for rp, b in e["bases"].items() if b is not None)
            read_rows.append(dict(qname=qn, rev=e["rev"], mapq=e["mapq"],
                                  ref_start=e["ref_start"], mate_start=e["mate_start"],
                                  tlen=e["tlen"], cig=e["cig"],
                                  n_window_bases=len(e["bases"])))
        report[sample + "_read_detail"] = read_rows

        # per-site consensus + non-ref counts in window
        site_rows = []
        for p in range(pos0 - W, pos0 + W + 1):
            bmap = {}
            for qn, e in by_read.items():
                b = e["bases"].get(p)
                if b:
                    bmap.setdefault(b, []).append(qn)
            if not bmap:
                continue
            top = max(bmap.items(), key=lambda kv: len(kv[1]))
            nbases = sum(len(v) for v in bmap.values())
            site_rows.append(dict(off=p - pos0, depth=nbases,
                                  top_base=top[0], n_top=len(top[1]),
                                  n_nonref=sum(len(v) for b, v in bmap.items() if b != top[0]),
                                  alt_n=len(bmap.get(alt, [])),
                                  ref_n=len(bmap.get(ref, [])),
                                  other_bases={b: len(v) for b, v in bmap.items()
                                               if b not in (top[0], ref, alt)}))
        report[sample + "_window_sites"] = site_rows

    # alt-read cycle positions (tumor only, from detail: recompute quickly)
    bt = bam_access.open_tumor()
    alt_cycle = []
    alt_detail = []
    for col in bt.pileup(a.chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[qpos].upper() != alt:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            alt_cycle.append(dict(qlen=qlen, qpos=qpos, cycle1=qpos + 1,
                                  cycle_from_end=qlen - qpos, rev=aln.is_reverse,
                                  bq=bq, mapq=aln.mapping_quality, nm=nm,
                                  qname=aln.query_name, ref_start=int(aln.reference_start),
                                  mate_start=int(aln.next_reference_start),
                                  tlen=int(aln.template_length),
                                  fwd=not aln.is_reverse,
                                  mate_same_start=(int(aln.next_reference_start) == int(aln.reference_start))))
    bt.close()
    report["tumor_alt_read_cycle"] = alt_cycle
    report["params"] = dict(window_half=W)

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()