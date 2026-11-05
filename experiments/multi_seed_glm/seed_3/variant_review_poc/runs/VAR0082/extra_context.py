import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS0, POS1 = "chr9", 32260558 - 1, 32260558

for name, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    print(f"==== {name} ====")
    for pileupcol in bam.pileup(CHROM, POS0, POS1 + 1, stepper="samtools",
                                min_base_quality=0, max_depth=10000):
        if pileupcol.reference_pos != POS0:
            continue
        print(f"depth={pileupcol.nsegments}")
        for r in pileupcol.pileups:
            if not r.alignment.mapping_quality >= 0:
                continue
            al = r.alignment
            if r.is_del or r.is_refskip:
                print(f"  {al.query_name[:24]:24s} pos={al.reference_start} del/skip strand={'+' if not al.is_reverse else '-'}")
                continue
            q = al.query_sequence[r.query_position]
            bq = al.query_qualities[r.query_position]
            mism = al.get_tag("NM") if al.has_tag("NM") else None
            # positions of mismatches vs ref within read (relative to this site)
            print(f"  {al.query_name[:28]:28s} start={al.reference_start} strand={'+' if not al.is_reverse else '-'} mapq={al.mapping_quality} bq={bq} base={q} nm={mism} sc_l={al.query_alignment_end} sc_r={al.infer_read_length()-al.query_alignment_end-1 if al.query_sequence else '?'} cig={al.cigarstring[:40]}")
