#!/usr/bin/env python
"""Probe 2: build local reference consensus from NM==0 tumor ref reads, then map
per-position mismatches of the 4 tumor alt reads against that consensus to see
whether their extra NM is a random noise pattern or a shared haplotype."""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr5", 67282064
START, END = 67282000, 67282110  # 0-based half-open

def aligned_subseq(aln):
    """Return (start0, seq) of read's aligned reference span (M/=/X only), from primary cigar."""
    out = []
    rp = aln.reference_start
    qi = 0
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):
            out.append((rp, aln.query_sequence[qi:qi + l]))
            rp += l; qi += l
        elif op in (1, 4):
            qi += l
        elif op == 2:
            rp += l
    return out

if __name__ == "__main__":
    bam = bam_access.open_tumor()
    # consensus from NM==0 ref reads
    counts = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, START, END, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p0 = col.reference_pos
        if not (START <= p0 < END):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                continue
            if nm > 0 or pr.query_position is None or aln.query_sequence is None:
                continue
            counts[p0][aln.query_sequence[pr.query_position].upper()] += 1
    consensus = {}
    for p, c in sorted(counts.items()):
        consensus[p] = c.most_common(1)[0][0]
    # print consensus snippet with counts
    covs = [sum(c.values()) for p, c in sorted(counts.items())]
    print("consensus coverage around locus (min/med/max):",
          min(covs), sorted(covs)[len(covs)//2], max(covs))
    print("consensus 67282020-67282100:",
          "".join(consensus.get(p, "N") for p in range(67282020, 67282100)))
    print("consensus base at 67282064 (0-based pos index):", consensus.get(67282063))
    # now the alt reads: mismatch vs consensus
    for col in bam.pileup(CHROM, 67282063, 67282064, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != 67282063:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.query_sequence[pr.query_position].upper() != "T":
                continue
            # only primary non-dup
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            segs = aligned_subseq(aln)
            mism, ins, dele = [], [], []
            for seg_start, qseq in segs:
                for k, qb in enumerate(qseq):
                    p = seg_start + k
                    cb = consensus.get(p)
                    if cb is None or cb == "N":
                        continue
                    if qb.upper() != cb:
                        mism.append(f"{p+1}{cb}>{qb.upper()}")
            print("\nread", aln.query_name, "len", aln.query_length or len(aln.query_sequence),
                  "mapq", aln.mapping_quality, "qpos", pr.query_position, "nm",
                  int(aln.get_tag("NM")) if aln.has_tag("NM") else None)
            print("  mismatches vs local consensus:", mism)
            print("  seq:", aln.query_sequence)
    bam.close()