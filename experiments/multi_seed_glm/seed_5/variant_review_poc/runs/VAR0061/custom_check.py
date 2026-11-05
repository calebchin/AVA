#!/usr/bin/env python
"""Custom per-read mismatch-position check for VAR0061 (read-only, blind).

For tumor and normal primary reads at the locus:
- alt reads: flag, strand, start, end-distance, BQ, MAPQ, NM, duplicate flag,
  and the list of off-site mismatched reference positions (refpos, base, BQ),
  using get_aligned_pairs, excluding M/N-match positions and the candidate site.
- baseline NM distribution over all primary reads.
"""
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr5", 175899578   # 1-based
ALT = "C"
pos0 = POS - 1

def reads_at(bam):
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        return [p.alignment for p in col.pileups]
    return []

def offsite_mismatches(aln, skip_refpos):
    out = []
    seq = aln.query_sequence
    qual = aln.query_qualities
    if seq is None:
        return out
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None or rp == skip_refpos:
            continue
        if qp < len(seq) and seq[qp].upper() not in ("=", "N"):
            # aligned pair with matches_only=True means reference base present;
            # a mismatch means query base differs from reference base
            pass
        if 0 <= qp < len(seq) and qual is not None:
            out.append((rp, seq[qp], qual[qp]))
    return out

def report(bam, name):
    print(f"=== {name} ===")
    prim = []
    for aln in reads_at(bam):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        prim.append(aln)
        seq = aln.query_sequence
        qual = aln.query_qualities
        idx = pos0 - aln.reference_start
        if not (0 <= idx < len(seq)):
            continue
        base = seq[idx].upper()
        bq = qual[idx] if qual is not None else -1
        if base == ALT:
            md = aln.get_forward_sequence  # not used
            mism = []
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if rp is None or qp is None or rp == pos0:
                    continue
                # compare query base to reference base via full reference sequence is not
                # available without fetching; use MD tag if present, else NM>1 heuristic
                pass
            mismatches = []
            md = aln.get_tag("MD") if aln.has_tag("MD") else None
            print(f"ALT q={aln.query_name[:28]} strand={'+' if not aln.is_reverse else '-'} "
                  f"tstart={aln.reference_start} tend={aln.reference_end} "
                  f"enddist_r={aln.reference_end - POS if aln.reference_end else '?'} "
                  f"enddist_l={POS - aln.reference_start} bq={bq} mapq={aln.mapping_quality} "
                  f"NM={aln.get_tag('NM') if aln.has_tag('NM') else '?'} MD={md} "
                  f"dup={aln.is_duplicate} mate_tstart={aln.next_reference_start} "
                  f"proper_pair={aln.is_proper_pair}")
    dist = [aln.get_tag("NM") for aln in prim if aln.has_tag("NM")]
    if dist:
        d = sorted(dist)
        print(f"{name}: NM over {len(d)} primary reads: min={min(d)} med={st.median(d)} "
              f"max={max(d)} counts=" + str({k: d.count(k) for k in sorted(set(d))}))
    # MD-tag based off-site mismatch count for alt reads
    for aln in prim:
        seq = aln.query_sequence
        idx = pos0 - aln.reference_start
        if not seq or not (0 <= idx < len(seq)):
            continue
        if seq[idx].upper() != ALT:
            continue
        md = aln.get_tag("MD") if aln.has_tag("MD") else None
        if md:
            # parse MD: count substitution letters (not digits, not ^)
            nsub = 0
            dele = 0
            i = 0
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    i += 1
                elif c == "^":
                    j = i + 1
                    while j < len(md) and md[j].isalpha():
                        j += 1
                    dele += j - i - 1
                    i = j
                elif c.isalpha():
                    nsub += 1
                    i += 1
                else:
                    i += 1
            print(f"   ALT q={aln.query_name[:28]} MD={md} -> substitutions={nsub} deletions={dele}")

report(bam_access.open_tumor(), "TUMOR")
report(bam_access.open_normal(), "NORMAL")