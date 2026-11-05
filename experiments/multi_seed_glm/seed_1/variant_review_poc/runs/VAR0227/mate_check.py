"""VAR0227: check if alt reads are mates of the same fragment (independent-template check)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 21068745 - 1
bam = bam_access.open_tumor()
for read in bam.fetch("chr14", POS0, POS0 + 1):
    seq = read.query_sequence
    qpos = None
    if seq is not None and read.reference_start is not None:
        refp = read.reference_start
        for op, l in read.cigartuples:
            if op in (0, 7, 8):
                if refp <= POS0 < refp + l:
                    qpos = read.query_alignment_start + 0  # not used
                    break
                refp += l
            elif op == 2:
                refp += l
    # simpler: use get_forward_sequence at pileup? do full walk
    qpos = None
    refp = read.reference_start
    q = 0
    for op, l in (read.cigartuples or []):
        if op == 4:
            q += l
            continue
        if op == 5:
            continue
        if op in (0, 7, 8):
            if refp <= POS0 < refp + l:
                qpos = q + (POS0 - refp)
                break
            refp += l; q += l
        elif op == 1:
            q += l
        elif op == 2 or op == 3:
            refp += l
    if qpos is None:
        continue
    if qpos < len(seq) and seq[qpos].upper() == "A":
        print(f"{read.query_name}\tstrand={'-' if read.is_reverse else '+'}\tstart={read.reference_start}\tend={read.reference_end}\t"
              f"mate_start={read.next_reference_start}\tmate_unmapped={read.mate_is_unmapped}\t"
              f"template_len={read.template_length}\tMQ={read.mapping_quality}\tBQ={read.query_qualities[qpos]}\tNM={read.get_tag('NM')}")
bam.close()