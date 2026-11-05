import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS1 = "chr14", 23248351
POS0 = POS1 - 1

t = open_tumor()
for r in t.fetch(CHROM, POS0, POS0 + 1):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    if r.reference_start > POS0 or POS0 >= r.reference_end:
        continue
    off = POS0 - r.reference_start
    b = r.query_sequence[off]
    if b == "T":
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        print(dict(name=r.query_name, strand="-" if r.is_reverse else "+",
                   start=r.reference_start + 1, readlen=r.infer_read_length(),
                   mq=r.mapping_quality, nm=nm,
                   pair_proper=r.is_proper_pair,
                   mate_start=r.next_reference_start + 1))
t.close()