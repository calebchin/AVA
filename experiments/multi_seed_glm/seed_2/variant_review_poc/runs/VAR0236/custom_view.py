import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

# 0-based coordinate of chr4:164755096 (1-based)
POS0 = 164755096 - 1

def view(fh, label):
    print(f"=== {label} ===")
    for pileupcol in fh.pileup("chr4", POS0, POS0 + 1, stepper="nofilter", max_depth=200):
        if pileupcol.reference_pos != POS0:
            continue
        for rd in pileupcol.pileups:
            aln = rd.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                tag = " (dup/secondary/supp)"
            else:
                tag = ""
            # distance of the variant base from read ends in reference coords
            qlen = aln.query_length
            ref_pos_in_read = rd.query_position  # index in read (0-based, in reference orientation)
            end_dist_left = ref_pos_in_read
            end_dist_right = (qlen - 1 - ref_pos_in_read) if qlen is not None else None
            base = aln.query_sequence[rd.query_position] if rd.query_position is not None and aln.query_sequence else "?"
            bq = aln.query_qualities[rd.query_position] if rd.query_position is not None and aln.query_qualities is not None else None
            print(f"{aln.query_name}\tflag={aln.flag}\tstrand={'rev' if aln.is_reverse else 'fwd'}\t"
                  f"ref_start={aln.reference_start}\tstart_dist={POS0 - aln.reference_start}\t"
                  f"ref_end={aln.reference_end}\tend_dist_ref={aln.reference_end - 1 - POS0}\t"
                  f"mate_start={aln.next_reference_start}\tmate_rev={aln.mate_is_reverse}\t"
                  f"tlen={aln.template_length}\tinsert={aln.get_tag('i') if aln.has_tag('i') else '-'}\t"
                  f"base={base}\tbq={bq}\tqpos={rd.query_position} enddistL={end_dist_left} enddistR={end_dist_right}\t"
                  f"MQ={aln.mapping_quality}{tag}")
    print()

view(open_tumor(), "TUMOR")
view(open_normal(), "NORMAL")