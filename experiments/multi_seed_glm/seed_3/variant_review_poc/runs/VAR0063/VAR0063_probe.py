import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr11", 1873867, "A", "G"
# 0-based left index of the locus in a read's ref span
locus0 = pos - 1

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=== %s ===" % name)
    for r in fh.fetch(chrom, locus0, locus0 + 1):
        if r.is_unmapped:
            continue
        # skip reads that don't actually cover the locus with aligned bases
        a_start = r.reference_start
        seq = r.query_sequence
        if seq is None:
            continue
        # check reference-aligned coverage
        if r.get_reference_positions() is None:
            continue
        if locus0 not in set(r.get_reference_positions(full_length=True) or []):
            continue
        # base at locus
        b_idx = list(r.get_reference_positions(full_length=True)).index(locus0)
        base = seq[b_idx]
        qual = r.query_qualities[b_idx] if r.query_qualities else -1
        is_alt = (base == alt)
        print("%s alt=%s flag=%d start=%d end=%d strand=%s mapq=%d bq=%d nm=%s len=%d" % (
            r.query_name, is_alt, r.flag, r.reference_start,
            r.reference_start + r.reference_length, "+" if not r.is_reverse else "-",
            r.mapping_quality, qual,
            r.get_tag("NM") if r.has_tag("NM") else "NA",
            r.reference_length))
        if is_alt:
            # show the last 12 bases of the read alignment with quals
            s = max(0, b_idx - 11)
            print("   qseq context: %s | locus base qual=%d" % (seq[s:b_idx+1], qual))
            # mate info
            print("   mate: start=%s proper=%s mpos_strand=%s" % (
                r.next_reference_start, r.is_proper_pair, r.mate_is_reverse))