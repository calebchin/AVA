import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr11", 42294699, "A", "T"
pos0 = POS - 1

def summarize(name, fh):
    nm_ref, nm_alt, alt_pos_in_read = [], [], []
    for r in fh.fetch(CHROM, pos0, pos0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # find query offset at POS
        off = r.get_reference_positions().index(pos0) if pos0 in r.get_reference_positions() else None
        if off is None:
            continue
        base = seq[off]
        tgt = nm_alt if base == ALT else nm_ref
        tgt.append(nm)
        if base == ALT:
            alt_pos_in_read.append((off, r.query_length, r.is_reverse))
    print(name, "ref NM dist:", collections.Counter(nm_ref), "alt NM dist:", collections.Counter(nm_alt))
    print(name, "alt read offset (0-based from read start):", alt_pos_in_read)

summarize("TUMOR", open_tumor())
summarize("NORMAL", open_normal())