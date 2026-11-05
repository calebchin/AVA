import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor

chrom, pos, ref, alt = "chr9", 32260558, "A", "C"
pos0 = pos - 1
h = open_tumor()

# 1) alt read CIGAR ops (indels?) + full mismatch detail vs overlapping ref-consensus impossible without fasta; just show CIGAR
print("== alt read CIGARs ==")
alts = []
for r in h.fetch(chrom, pos0, pos):
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    seq = r.query_sequence
    off = next((q for q, rp in r.get_aligned_pairs(matches_only=True) if rp == pos0), None)
    if off is None: continue
    if seq[off] != alt: continue
    alts.append(r)
    print(r.query_name, "cigar:", r.cigarstring, "NM:", r.get_tag("NM") if r.has_tag("NM") else None,
          "mate:", r.next_reference_start, "tid:", r.next_reference_id, "insert:", abs(r.template_length))
    # mate
    if r.next_reference_id == r.reference_id:
        for m in h.fetch(chrom, r.next_reference_start, r.next_reference_start+1):
            if m.query_name == r.query_name and m.is_read1 != r.is_read1 and not m.is_secondary:
                moff = next((q for q, rp in m.get_aligned_pairs(matches_only=True) if rp == pos0), None)
                if moff is not None:
                    print("   mate covers site: base=%s bq=%s" % (m.query_sequence[moff],
                          m.query_qualities[moff] if m.query_qualities else None))
                else:
                    print("   mate aligned but does NOT cover site")
                break
        else:
            print("   mate not found in fetch window")
# 2) how many forward reads total, and their positions/bqs
print("\n== forward-strand ref reads at site (bq,qlen,d3,d5) ==")
for r in h.fetch(chrom, pos0, pos):
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    if r.is_reverse: continue
    seq = r.query_sequence
    off = next((q for q, rp in r.get_aligned_pairs(matches_only=True) if rp == pos0), None)
    if off is None: continue
    if seq[off] == alt: continue
    print(seq[off], r.query_qualities[off], "qlen", len(seq), "d5", off, "d3", len(seq)-1-off,
          "start", r.reference_start)
