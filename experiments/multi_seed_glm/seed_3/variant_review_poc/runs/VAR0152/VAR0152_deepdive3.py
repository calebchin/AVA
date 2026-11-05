#!/usr/bin/env python
"""Custom deep-dive #3 for VAR0152: MD tag + reference positions, no external fetch."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr17", 17903637

def run(label, opener):
    bam = opener()
    print("=" * 30, label, "=" * 30)
    n = {"A":0,"C":0,"G":0,"T":0,"N":0}
    g_rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            base = aln.get_forward_sequence()[pr.query_position].upper()
            bq = aln.query_qualities[pr.query_position]
            n[base] = n.get(base, 0) + 1
            if base == "G":
                g_rows.append((bq, aln, pr))
    print(f"  base counts fwd-orientation: {n}")
    for bq, aln, pr in g_rows:
        refseq = aln.get_reference_sequence()           # aligned reference slice
        obsseq = aln.query_sequence                     # raw read (original orientation)
        qual = aln.query_qualities
        is_fwd = not aln.is_reverse
        # map forward-orientation query position to read-orientation qpos
        read_len = len(obsseq)
        qpos_read = pr.query_position if is_fwd else read_len - 1 - pr.query_position
        mis = []
        if aln.has_tag("MD"):
            # parse MD against read: use get_reference_positions for full alignment
            rp = aln.get_reference_positions()
            for q in range(len(rp)):
                rbase = refseq[q].upper() if q < len(refseq) else "N"
                obase = (obsseq[q] if is_fwd else obsseq[len(obsseq)-1-q]).upper()
                if rbase != obase:
                    mis.append((rp[q], rbase, obase, qual[q] if q < len(qual) else None))
        nm = aln.get_tag("NM") if aln.has_tag("NM") else "?"
        print(f"  G-read start={aln.reference_start} end_ref={aln.reference_end} "
              f"strand={'F' if is_fwd else 'R'} read2={aln.is_read2} mapq={aln.mapping_quality} "
              f"bq_site={bq} nm={nm} cigar={aln.cigarstring} name={aln.query_name[:24]}")
        print(f"     MD={aln.get_tag('MD') if aln.has_tag('MD') else 'none'}")
        print(f"     mismatches(ref0pos, ref, obs, bq): {mis}")
    bam.close()

run("tumor", bam_access.open_tumor)
run("normal", bam_access.open_normal)
