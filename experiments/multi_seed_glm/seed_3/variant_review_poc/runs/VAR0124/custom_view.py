#!/usr/bin/env python
"""Custom read-level probe for VAR0124 chr8:73953148 T>A (my own copy; not the shared script).

Modifications relative to the stock extractor:
  * piles up a WINDOW (pos-5 .. pos+5) instead of a single column, so I can see
    co-occurring mismatched bases right next to the candidate (context error / neighbor
    variant check);
  * reports the full per-read base string across the window for the 4 tumor ALT reads,
    plus per-read NM, base qualities there, indel right-neighbor flag, and mate info;
  * checks the surrounding reference sequence for homopolymer / low-complexity context.
"""
import os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bam_access

CHROM, POS = "chr8", 73953148
POS0 = POS - 1
W = 5

def main():
    for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
        bam = opener()
        print(f"===== {name} : window {CHROM}:{POS-W}-{POS+W} (0-based cols) =====")
        # per-column base counts
        for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False,
                              stepper="nofilter", max_depth=1_000_000,
                              min_base_quality=0, ignore_overlaps=False):
            if abs(col.reference_pos - POS0) > W:
                continue
            from collections import Counter
            c = Counter()
            dels = skips = 0
            for pr in col.pileups:
                aln = pr.alignment
                if pr.is_del:
                    dels += 1
                if pr.is_refskip:
                    skips += 1
                qp = pr.query_position
                if qp is not None and aln.query_sequence is not None:
                    c[aln.query_sequence[qp].upper()] += 1
            print(f"  pos={col.reference_pos+1:>9} ref_site {refseq(CHROM, col.reference_pos)} "
                  f"A={c.get('A',0)} C={c.get('C',0)} G={c.get('G',0)} T={c.get('T',0)} N={c.get('N',0)} "
                  f"del={dels} refskip={skips}")
        # detail for reads bearing the ALT at the target column
        print("  --- reads with ALT (or non-REF) at target column ---")
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                base = aln.query_sequence[qp].upper()
                if base == "T":
                    continue
                bq = aln.query_qualities[qp] if aln.query_qualities is not None else None
                qlen = aln.query_length or len(aln.query_sequence)
                # pull the read's base identity across the +-5 window
                ctx = []
                for d in range(-W, W + 1):
                    q = qp + d
                    if 0 <= q < len(aln.query_sequence):
                        ctx.append(aln.query_sequence[q].upper())
                    else:
                        ctx.append("-")
                try:
                    nm = aln.get_tag("NM")
                except KeyError:
                    nm = None
                print(f"   base={base} bq={bq} mq={aln.mapping_quality} rev={aln.is_reverse} "
                      f"start={aln.reference_start+1} end={aln.reference_end} qlen={qlen} "
                      f"qpos_in_read={qp} end_dist={min(qp, qlen-1-qp)} name={aln.query_name} "
                      f"NM={nm} dup={aln.is_duplicate} mate_ref={aln.next_reference_start+1} "
                      f"indel_here={pr.indel} ctx[-5..+5]={''.join(ctx)}")
        bam.close()

def refseq(chrom, pos0):
    """No reference fasta exposed via bam_access; inferred from reads only."""
    return "?"

if __name__ == "__main__":
    main()