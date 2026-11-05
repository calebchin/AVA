import sys, traceback
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
chrom, pos0 = "chr9", 32260558-1
alt = "C"
h = open_tumor()
alts = []
for r in h.fetch(chrom, pos0, pos0+1):
    if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
    seq = r.query_sequence
    off = next((q for q, rp in r.get_aligned_pairs(matches_only=True) if rp == pos0), None)
    if off is None or seq[off] != alt: continue
    alts.append(r)
print("alt reads found:", len(alts))
for r in alts:
    print(r.query_name, "cigar:", r.cigarstring, "NM:", r.get_tag("NM") if r.has_tag("NM") else None,
          "start:", r.reference_start, "mate_start:", r.next_reference_start, "tid:", r.next_reference_id,
          "ins:", abs(r.template_length), "flag:", r.flag)
    try:
        found = False
        for m in h.fetch(chrom, r.next_reference_start, r.next_reference_start+2):
            if m.query_name == r.query_name and (m.is_read1 != r.is_read1) and not (m.is_secondary or m.is_supplementary):
                found = True
                moff = next((q for q, rp in m.get_aligned_pairs(matches_only=True) if rp == pos0), None)
                print("   mate covers site:", moff is not None, ("base=%s bq=%s" % (m.query_sequence[moff], m.query_qualities[moff])) if moff is not None else "site not in mate alignment")
                break
        if not found:
            print("   mate NOT present (window fetch)")
    except Exception as e:
        print("   mate fetch error:", e)
