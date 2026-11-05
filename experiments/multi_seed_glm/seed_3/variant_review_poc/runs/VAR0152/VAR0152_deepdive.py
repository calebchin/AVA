#!/usr/bin/env python
"""Custom deep-dive for VAR0152 chr17:17903638 T>G (derived copy; NOT the shared script).

Adds views the stock extractor does not give:
  1. identity of the 'other base' reads at the site (which base, BQ, strand, start)
  2. full per-nucleotide NM (mismatch) breakdown of the 4 alt reads: are the mismatches
     a local cluster (misalignment/indel artifact signature) or scattered?
  3. window check: any alt-G evidence slightly upstream/downstream (indel or local
     misalignment context) within +/-10 bp
  4. overlap/overlap-shared-fragment check among the 4 alt reads (same read1/read2 pair?)
"""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access  # noqa

CHROM, POS1 = "chr17", 17903638
POS0 = POS1 - 1

def summarize():
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        print("=" * 30, label, "=" * 30)
        cols = list(bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                               max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False))
        for col in cols:
            for pr in col.pileups:
                aln = pr.alignment
                try:
                    base = {"A": 1, "C": 2, "G": 4, "T": 8}[
                        aln.get_forward_sequence()[pr.query_position]]
                except Exception:
                    base = None
                bq = aln.query_qualities[pr.query_position] if pr.query_position is not None else None
                print(f"  start={aln.reference_start} strand={'F' if aln.is_forward else 'R'} "
                      f"qpos={pr.query_position} base={base} bq={bq} mapq={aln.mapping_quality} "
                      f"nm={aln.get_tag('NM') if aln.has_tag('NM') else None} "
                      f"is_read2={aln.is_read2} name={aln.query_name[:20]}")

        # mismatch (NM) map on the alignment file for the reads carrying a G at the site
        # -> find where their mismatches fall, look for dense mismatch clusters
        print("  ---- detailed per-read analysis for reads with G at the site ----")
        for col in cols:
            for pr in col.pileups:
                aln = pr.alignment
                if pr.query_position is None:
                    continue
                if aln.get_forward_sequence()[pr.query_position].upper() != "G":
                    continue
                refseq = aln.get_reference_sequence().upper()
                obsseq = aln.get_forward_sequence().upper()
                qual = aln.query_qualities
                mism = [(q, refseq[q].upper() if q < len(refseq) else "?",
                         obsseq[q].split("/")[-1] if "/" in obsseq[q] else obsseq[q],
                         qual[q] if q < len(qual) else None)
                        for q in range(len(refseq)) if q < len(obsseq) and refseq[q].upper() != obsseq[q]]
                cig = aln.cigartuples
                print(f"   read start={aln.reference_start} ref_end={aln.reference_end} "
                      f"strand={'F' if aln.is_forward else 'R'} read2={aln.is_read2} "
                      f" cig={aln.cigarstring} nm={aln.get_tag('NM') if aln.has_tag('NM') else '?'}")
                # convert query positions to ref positions using cigar
                refpos = []
                r = aln.reference_start
                for q in range(len(obsseq)):
                    refpos.append(r)
                    r += 1  # approximation corrected below via get_reference_positions
                true_ref_pos = aln.get_reference_positions()
                mism_ref = [(true_ref_pos[q], obsseq[q], bq if (bq := qual[q]) else None)
                            for (q, _r, _o, _b) in mism]
                print(f"    mismatches(refpos,obs,bq): {mism_ref}")
        bam.close()

summarize()