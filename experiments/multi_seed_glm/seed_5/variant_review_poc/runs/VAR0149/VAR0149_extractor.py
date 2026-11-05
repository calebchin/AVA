#!/usr/bin/env python
"""Custom extractor copy for VAR0149 (chr1:201176477 T>G).

Base: scripts/extract_pileup_features.py (shared, unmodified).
Added features:
  1. qname grouping of alt reads -> independent molecule count (mate pairs of the
     same fragment counted once), mate-overlap check.
  2. Local context: per-read mismatches/indels within +/-15 bp of the candidate,
     for alt reads vs a background sample of ref reads (misalignment signal).
  3. Neighbor pileup: for +/-30 bp around the candidate, count alt-type mismatches
     (any non-ref base at VAF<0.15) in tumor -> nearby error cluster check.
  4. Confirm the reference base at the locus from the reads themselves.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 201176477, "T", "G"
POS0 = POS1 - 1
FLANK = 15


def mismatches_in_window(aln, qpos):
    """Count differences to ref (excluding the candidate base itself) within +/-FLANK
    of the candidate, using the alignment CIGAR walk."""
    out = []
    # walk aligned pairs
    apos = aln.reference_start
    qseq = aln.query_sequence
    qual = aln.query_qualities
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):  # M/=/X
            if apos <= POS0 + FLANK and POS0 - FLANK <= apos + l:
                for i in range(l):
                    rp = apos + i
                    if abs(rp - POS0) <= FLANK and rp != POS0:
                        if apos + i - aln.reference_start < len(qseq):
                            out.append((rp, qseq[apos + i - aln.reference_start]))
        elif op == 1:  # I
            pass
        elif op == 2:  # D
            if abs(apos - POS0) <= FLANK:
                out.append((apos, "-del%d" % l))
        if op in (0, 2, 3, 7, 8):
            apos += l
    return out


def neighbor_scan(bam):
    """For each position +/-30 bp, count non-reference-base mismatches among primary
    reads (VAF), relative to the site's consensus base."""
    from collections import Counter, defaultdict
    res = {}
    refpos = {}
    for col in bam.pileup(CHROM, POS0 - 30, POS0 + 31, stepper="nofilter",
                          max_depth=100000, min_base_quality=0):
        counts = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            counts[aln.query_sequence[qp].upper()] += 1
        total = sum(v for b, v in counts.items())
        if total == 0:
            continue
        cons, cn = counts.most_common(1)[0]
        pos1 = col.reference_pos + 1
        refpos[pos1] = cons
        minor = total - cn
        minor_bases = {b: v for b, v in counts.items() if b != cons and v > 0}
        res[pos1] = dict(depth=total, consensus=cons, minor=minor,
                         minor_bases=minor_bases, minor_vaf=round(minor / total, 4))
    return res, refpos


def main():
    out = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        qnames = {}
        alt_reads = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=100000, min_base_quality=0):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                base = aln.query_sequence[qp].upper()
                rec = dict(qname=aln.query_name, base=base, is_read1=bool(aln.is_read1),
                           is_read2=bool(aln.is_read2), mate_start=aln.next_reference_start,
                           mate_site=bool(aln.next_reference_start is not None and
                                          abs(aln.next_reference_start - POS0) < 300),
                           strand=("-" if aln.is_reverse else "+"),
                           ref_start=int(aln.reference_start),
                           nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                           mism_local=mismatches_in_window(aln, qp),
                           baseq=int(aln.query_qualities[qp]) if aln.query_qualities else None)
                qnames.setdefault(rec["qname"], []).append(rec)
                if base == ALT:
                    alt_reads.append(rec)
        res_n, refpos_n = neighbor_scan(bam)
        frag_groups = {}
        for q, rl in qnames.items():
            if any(r["base"] == ALT for r in rl):
                frag_groups[q] = rl
        indep_mols = 0
        mate_pairs = 0
        for q, rl in frag_groups.items():
            alts = [r for r in rl if r["base"] == ALT]
            if len(rl) >= 2:
                mate_pairs += 1
            indep_mols += 1  # one qname = one molecule (pair)
        out[tag] = dict(
            alt_reads=len(alt_reads),
            alt_qnames=len(frag_groups),
            alt_fragments_covered_by_both_mates=mate_pairs,
            alt_read_detail=[
                {k: v for k, v in r.items()}
                for q, rl in frag_groups.items() for r in rl],
            neighbor_window=[{**v, "pos": p} for p, v in sorted(res_n.items())
                             if POS0 - 30 <= p - 1 <= POS0 + 30]
        )
        # ref base confirmation at the site (consensus among primary reads)
        site = res_n.get(POS1)
        out[tag]["site_consensus"] = site
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0149/extra_evidence.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    # compact stdout
    for tag in ("tumor", "normal"):
        d = out[tag]
        print(f"== {tag}: alt_reads={d['alt_reads']} alt_qnames={d['alt_qnames']} "
              f"both_mates_cover_site={d['alt_fragments_covered_by_both_mates']}")
        for r in d["alt_read_detail"]:
            print("   alt-read", r["qname"], r["base"], "strand", r["strand"], "BQ", r["baseq"],
                  "NM", r["nm"], "mate_site", r["mate_site"], "ref_start", r["ref_start"],
                  "local_mism(+-15bp excl candidate)", r["mism_local"])
        nb = [n for n in d["neighbor_window"] if n["pos"] != POS1 and n["minor"] > 0]
        print("   neighbors with minor alleles:", len(nb))
        for n in nb[:20]:
            print("     +", n["pos"], "depth", n["depth"], "consensus", n["consensus"],
                  "minor", n["minor"], n["minor_bases"], "VAF", n["minor_vaf"])
        print("   site consensus:", d["site_consensus"])


if __name__ == "__main__":
    main()