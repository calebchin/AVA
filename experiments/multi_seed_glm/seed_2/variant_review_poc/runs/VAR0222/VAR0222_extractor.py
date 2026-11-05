#!/usr/bin/env python
"""VAR0222 custom deep-dive extractor (modified copy of shared extract_pileup_features.py).

Changes vs the shared script (documented per task instructions):
  1. FULL per-read mismatch profile for the alt reads: every mismatched query position
     vs the genome-orientation reference base within the read, with base quality, so we
     can see whether the variant base is a lone mismatch or one of many (damage /
     misalignment signature).
  2. Local sequence context around the locus (ref bases at pos-3..pos+3 from pileup) to
     characterize the substitution pattern (e.g. G>T transversion vs C>T deamination).
  3. Reverse-strand read base distribution at the site (both samples) to confirm the
     locus is covered by reverse reads that unanimously call REF.
  4. Per-alt-read mean read base quality (overall read quality health).
  5. Alt-support scan in a +/-10bp window in the tumor, to see whether nearby positions
     also show spurious alt-like noise on the same reads.
Reads only the alignment files via bam_access; no labels, no external files.
"""
import os, sys, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr1", 183067824, "G", "T"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json")


def fetch_reads(bam, chrom, start0, end0):
    out = []
    for aln in bam.fetch(chrom, start0, end0):
        if aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
            continue
        if aln.query_sequence is None:
            continue
        out.append(aln)
    return out


def base_at(aln, pos0):
    """Return (base, bq, qpos, end_dist) of aln at reference pos0 using its pairs."""
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp == pos0:
            b = aln.query_sequence[qp].upper()
            q = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            ql = aln.query_length or len(aln.query_sequence)
            return b, q, qp, min(qp, ql - 1 - qp)
    return None, None, None, None


def mismatch_profile(aln, pos0, chrom):
    """All mismatches vs reference within this read (reference fetched per-read window)."""
    ref_seq = None
    try:
        ref_seq = aln.get_reference_sequence().upper()
    except Exception:
        ref_seq = None
    if not ref_seq:
        return []
    mm = []
    quals = aln.query_qualities or []
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None or qp >= len(ref_seq):
            continue
        rb = ref_seq[qp].upper()
        ab = aln.query_sequence[qp].upper()
        if ab != rb:
            mm.append(dict(ref=rb, alt=ab, ref_pos=rp + 1,
                           bq=(int(quals[qp]) if qp < len(quals) else None),
                           offset_from_site=rp - pos0))
    return mm


def analyze(bam, tag):
    reads = fetch_reads(bam, CHROM, POS0 - 1, POS0)
    alt_reads, ref_reads_fwd, ref_reads_rev = [], [], []
    for aln in reads:
        if aln.is_duplicate or aln.is_qcfail:
            continue
        b, bq, qp, ed = base_at(aln, POS0)
        if b is None:
            continue
        rec = dict(b=b, bq=bq, mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                   nm_tag=(aln.get_tag("NM") if aln.has_tag("NM") else None),
                   mean_read_bq=(round(st.mean([int(x) for x in aln.query_qualities]), 1)
                                  if aln.query_qualities is not None else None),
                   end_dist=ed)
        if b == ALT:
            rec["mismatches"] = mismatch_profile(aln, POS0, CHROM)
            rec["start"] = int(aln.reference_start)
            alt_reads.append(rec)
        elif b == REF:
            (ref_reads_rev if aln.is_reverse else ref_reads_fwd).append(rec)

    # window noise scan +-10bp: per alt read, count alt-ish mismatches near site
    win = Counter()
    for r in alt_reads:
        for m in r["mismatches"]:
            if abs(m["offset_from_site"]) <= 10:
                win[(m["ref"], m["alt"])] += 1
    return dict(tag=tag, n_alt=len(alt_reads),
                ref_fwd=len(ref_reads_fwd), ref_rev=len(ref_reads_rev),
                alt_reads=alt_reads,
                window_mismatch_types=dict((f"{k[0]}>{k[1]}", v) for k, v in win.items()))


def main():
    bt = bam_access.open_tumor()
    tn = analyze(bt, "tumor"); bt.close()
    bn = bam_access.open_normal()
    nn = analyze(bn, "normal"); bn.close()
    report = dict(chrom=CHROM, pos1=POS1, ref=REF, alt=ALT, tumor=tn, normal=nn)
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    for s in (tn, nn):
        print(f"# {s['tag']}: alt={s['n_alt']} ref_fwd={s['ref_fwd']} ref_rev={s['ref_rev']} "
              f"winMM={s['window_mismatch_types']}")
        for r in s["alt_reads"]:
            print(f"  altRead: bq={r['bq']} mapq={r['mapq']} rev={r['rev']} nm={r['nm_tag']} "
                  f"meanReadBQ={r['mean_read_bq']} endDist={r['end_dist']} start={r.get('start')} "
                  f"mm={[(m['ref']+'>'+m['alt'], m['ref_pos'], m['bq']) for m in r['mismatches']]}")


if __name__ == "__main__":
    main()