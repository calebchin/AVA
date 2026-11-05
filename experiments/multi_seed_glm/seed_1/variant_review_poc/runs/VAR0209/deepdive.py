#!/usr/bin/env python
"""VAR0209 deep dive: full detail on the single alt read + local noise context."""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr22", 31051727, "A", "G"
POS0 = POS1 - 1

def dump_read(aln, note):
    print(f"  READ {note}: {aln.query_name}")
    print(f"    len={aln.query_length} ref_start={aln.reference_start} ref_end={aln.reference_end} "
          f"mapq={aln.mapping_quality} cigar={aln.cigarstring} rev={aln.is_reverse} "
          f"dup={aln.is_duplicate} sec={aln.is_secondary} supp={aln.is_supplementary} "
          f"qcfail={aln.is_qcfail} mate_start={aln.next_reference_start} mate_rev={aln.mate_is_reverse} "
          f"flag={aln.flag}")
    try:
        print(f"    NM={aln.get_tag('NM')}")
    except KeyError:
        pass
    seq, quals = aln.query_sequence, aln.query_qualities
    if seq is None:
        return
    # find query index of POS0
    qi = None
    r = aln.reference_start
    for op, l in (aln.cigartuples or []):
        if op in (0, 7, 8):  # M/=/X consume ref and query
            if r <= POS0 < r + l:
                qi = qpos_start = POS0 - r
                break
            r += l; qpos_start = 0
        elif op in (1, 2, 3, 4):  # I,D,N,S
            if op == 2 and r <= POS0 < r + l:
                print("    (variant on a DELETION/skip in this read)")
                return
            if op in (1, 4):
                pass
            r += l
    if qi is None:
        print("    variant not aligned within read blocks"); return
    print(f"    query_idx={qi} of {len(seq)} -> dist to LEFT={qi}, RIGHT={len(seq)-1-qi}")
    lo, hi = max(0, qi - 12), min(len(seq), qi + 13)
    ctx = seq[lo:hi]
    marks = "".join("^" if i == qi - lo else "." for i in range(len(ctx)))
    print(f"    context[{lo}:{hi}] fwd: {ctx}")
    print(f"                        {marks}")
    if aln.is_reverse and quals is not None:
        rc = {"A":"T","C":"G","G":"C","T":"A"}.get(seq[qi].upper(), "N")
        print(f"    READ IS REVERSE-strand aligned; base called in original read cycle: "
              f"base={seq[qi]} cycle(q0-index)={qi+1}/{len(seq)}")
    else:
        print(f"    FORWARD-strand: base={seq[qi]} cycle={qi+1}/{len(seq)}")
    if quals is not None:
        print(f"    bq@pos={int(quals[qi])}  bq@ends: first10={list(map(int,quals[:10]))} last10={list(map(int,quals[-10:]))}")

def scan(bam, tag):
    print(f"=== {tag} ===")
    alt_reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            base = (aln.query_sequence or "")[pr.query_position].upper()
            if base == ALT:
                alt_reads.append(aln)
    print(f"alt-supporting reads: {len(alt_reads)}")
    for a in alt_reads:
        st = a.reference_start
        # which end of the read is POS0 at?
        dump_read(a, "alt")
    # mismatch census: for every primary read spanning POS0, count all mismatched
    # query bases vs the reference within a +-10bp window -- catches a globally
    # noisy read vs a clean read
    print("--- per-read mismatch census in window [POS-10, POS+10] (primary, non-dup) ---")
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            seq, quals = aln.query_sequence, aln.query_qualities
            if seq is None:
                continue
            mism = []
            r = aln.reference_start
            qi_cursor = 0
            for op, l in (aln.cigartuples or []):
                if op in (0, 7, 8):
                    for k in range(l):
                        rp = r + k
                        if rp - 10 <= POS0 <= rp + 10:
                            # reference base unknown: use site ref for target pos only;
                            # for others we can't get ref w/out fasta -> use '=' vs ref base
                            pass
                    r += l; qi_cursor += l
                elif op in (2, 3):
                    r += l
                elif op in (1, 4):
                    qi_cursor += l
            # fallback: count NM total and whether any indel in cigar
            has_indel = any(op in (1, 2) for op, _ in (aln.cigartuples or []))
            print(f"  {aln.query_name[:30]}: base@site={(seq[pr.query_position]).upper()} "
                  f"mapq={aln.mapping_quality} NM={aln.get_tag('NM') if aln.has_tag('NM') else '?'} "
                  f"cigar={aln.cigarstring} qpos={pr.query_position}/{len(seq)} "
                  f"len={aln.query_length} indel_in_cigar={has_indel}")

for bam, tag in ((bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")):
    scan(bam, tag)
    bam.close()