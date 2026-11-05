import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr7", 57956026

def probe(name, handle):
    print(f"===== {name} =====")
    for read in handle.fetch(CHROM, POS-1, POS+1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate: continue
        if not (read.reference_start <= POS < read.reference_end): continue
        if read.query_sequence[read.get_aligned_pairs()[ [p[1] for p in read.get_aligned_pairs()].index(POS) ][0]] != "G": continue
        md = read.get_tag("MD") if read.has_tag("MD") else None
        print({"strand":"-" if read.is_reverse else "+","ref_start":read.reference_start,"read_len":read.query_length,
               "mapq":read.mapping_quality,"nm":md,"softclip":sum(l for op,l in read.cigartuples if op==4),
               "mate_start":read.next_reference_start,"proper":read.is_proper_pair,
               "end_dist_pos_to_end": min(POS-read.reference_start, read.reference_end-1-POS)})

probe("TUMOR", open_tumor())
probe("NORMAL", open_normal())
