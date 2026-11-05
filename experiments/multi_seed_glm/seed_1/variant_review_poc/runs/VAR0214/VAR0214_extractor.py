#!/usr/bin/env python
"""VAR0214 modified extractor copy.

Based on shared extract_pileup_features.py (unchanged core features are emitted
first so the base report matches), plus custom read-level views I judge relevant
for this low-VAF A>T candidate:

  1. ALT_READ_MISMATCH_MAP: for each primary tumor alt read, mismatches vs the
     local pileup consensus within pos +/- 60 bp (cigar-wise aligned), with their
     base qualities -- to see whether alt reads carry additional co-occurring
     mismatches (misalignment / damage signature) and where the Q11 bases fall.
  2. NEIGHBOR_VARIANT_CONTEXT: full pileup of all non-reference bases in a
     +/-10 bp window on both sides (tumor and normal) -- to see if this A>T sits
     in a cluster of low-BQ mismatches (flow/edge artifact) rather than alone.
  3. ALT_WINDOW_BASEQ: base-quality profile of the 11-base window centered on
     the alt base in each alt read (tail-decay check).
  4. Mate-level check: for each alt read, the mate's base at the locus
     (molecular concordance) -- reads from the same fragment whose mate carries
     ref indicate the alt is a one-off sequencing error within the fragment.

No labels, no annotations, only the two alignment files via bam_access.
"""
import argparse, json, os, sys, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

FLANK = 60   # bp each side for the per-read mismatch map


def pileup_consensus_and_alts(bam, chrom, pos1, flank):
    """Return dict pos1 -> {'consensus': (base,count), 'counts': Counter, 'bq': list}."""
    pos0 = pos1 - 1
    out = {}
    for col in bam.pileup(chrom, pos0 - flank, pos0 + flank + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        counts = Counter(); bqs = defaultdict(list)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            counts[b] += 1
            if aln.query_qualities is not None:
                bqs[b].append(int(aln.query_qualities[qpos]))
        if counts:
            top = counts.most_common(1)[0]
            out[p1] = dict(consensus=top[0], n=top[1], counts=dict(counts), bq=bqs)
    return out


def read_mismatch_positions(aln, chrom, pos0, ref_pos1_to_cons):
    """List of (ref_pos1, read_base, ref_cons_base, bq) mismatches vs consensus."""
    if aln.query_sequence is None or aln.reference_end is None or aln.reference_start is None:
        return []
    mm = []
    if aln.query_qualities is not None:
        q = aln.query_qualities
        seq = aln.query_sequence
    pairs = aln.get_aligned_pairs(matches_only=True)
    for qp, rp in pairs:
        if rp is None or qp is None:
            continue
        p1 = rp + 1
        cons = ref_pos1_to_cons.get(p1)
        if cons is None:
            continue
        base = seq[qp].upper()
        if base != cons["consensus"] and cons["n"] >= 5:
            bq = int(q[qp]) if q is not None else None
            mm.append((p1, base, cons["consensus"], bq))
    return mm


def window_baseq(aln, pos0, half=5):
    """BQs of the window centered on pos0 aligned positions, and end-distance."""
    if aln.query_qualities is None:
        return None
    pairs = aln.get_aligned_pairs(matches_only=True)
    qpos = None
    for qp, rp in pairs:
        if rp == pos0:
            qpos = qp
            break
    if qpos is None:
        return None
    return [int(aln.query_qualities[i]) if aln.query_qualities[i] is not None else None
            for i in range(max(0, qpos - half), min(len(aln.query_sequence), qpos + half + 1))]


def mate_lookup(bam, chrom, pos0, qname, is_read1_on_alt):
    """Base the mate carries at the locus; fetches in the loop are unsafe only
    when nested, this runs on its own handle after the main loop ended."""
    try:
        for m in bam.fetch(chrom, pos0, pos0 + 1):
            if m.query_name == qname and (m.is_read1 != is_read1_on_alt):
                for qp, rp in m.get_aligned_pairs(matches_only=True):
                    if rp == pos0:
                        b = m.query_sequence[qp].upper()
                        bq = int(m.query_qualities[qp]) if m.query_qualities is not None else None
                        return dict(base=b, bq=bq, mapq=int(m.mapping_quality))
        return None
    except Exception as e:
        return dict(error=str(e))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos0 = a.pos - 1
    ref = a.ref.upper(); alt = a.alt.upper()

    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=ref, alt=alt, custom_views=True)

    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        cons = pileup_consensus_and_alts(bam, a.chrom, a.pos, FLANK)
        site = cons.get(a.pos, {})
        site["counts"] = dict(site["counts"])
        sample = dict(depth_consensus=site.get("n"), counts=site.get("counts"))
        # per-base mean BQ at the site
        sample["baseq_by_base"] = {
            b: dict(n=len(v), mean=round(st.mean(v), 1)) for b, v in site.get("bq", {}).items()}

        all_mism = defaultdict(list)  # offset -> [(bq, is_alt_read)]
        for w in (-10, -5, -3, -2, -1, 1, 2, 3, 5, 10):
            c = cons.get(a.pos + w, {})
            if c:
                nonc = {b: n for b, n in c["counts"].items() if b != c["consensus"]}
                sample.setdefault("window_counts", {})[f"{w:+d}"] = dict(
                    consensus=c["consensus"], n=c["n"], nonref=nonc)

        alt_reads, ref_reads_mm = [], []
        for aln in bam.fetch(a.chrom, pos0, pos0 + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            pairs = aln.get_aligned_pairs(matches_only=True)
            qpos = next((qp for qp, rp in pairs if rp == pos0), None)
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            if base != alt:
                # collect nearby mismatches for non-alt reads too (background rate)
                mm = read_mismatch_positions(aln, a.chrom, pos0, cons)
                ref_reads_mm.append(len(mm))
                continue
            mm = read_mismatch_positions(aln, a.chrom, pos0, cons)
            wb = window_baseq(aln, pos0)
            alt_reads.append(dict(  # mate filled in AFTER the loop: an in-loop
                # bam.fetch corrupts pysam's active outer iteration state
                strand=("-" if aln.is_reverse else "+"), bq=bq, qname=aln.query_name,
                first_in_pair=aln.is_read1,
                mapq=int(aln.mapping_quality), read_len=aln.query_length,
                pos_in_read=qpos, end_dist=min(qpos, aln.query_length - 1 - qpos),
                cigar=aln.cigarstring, nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                mismatch_list=mm, window_baseq=wb, mate=None,
                ref_start=int(aln.reference_start), mate_ref_start=int(aln.next_reference_start),
                tlen=int(aln.template_length)))
        # second pass on a FRESH handle: mate base at the locus for each alt read
        bam2 = opener()
        for r in alt_reads:
            r["mate"] = mate_lookup(bam2, a.chrom, pos0, r["qname"], r["first_in_pair"])
        bam2.close()

        sample["alt_reads"] = alt_reads
        sample["non_alt_reads_with_nearby_mm"] = dict(
            n=len(ref_reads_mm), mean=round(st.mean(ref_reads_mm), 2) if ref_reads_mm else None,
            max=max(ref_reads_mm) if ref_reads_mm else None,
            zero=sum(1 for x in ref_reads_mm if x == 0))
        report[tag] = sample
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()