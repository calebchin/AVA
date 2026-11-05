import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos, ref, alt = "chr22", 31051727, "A", "G"
p0 = pos - 1

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    for r in bam.fetch(chrom, p0, p0 + 1):
        if r.get_duplicate() or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        # translate ref position to query index
        qi = r.get_reference_positions(full_length=True)
        idx = None if qi is None or len(qi) <= p0 - r.reference_start else None
        # easier: walk pairs
        idx = None
        for rp, q in zip(r.get_reference_positions(), r.get_forward_qualities() if False else []):
            pass
        rp_list = r.get_reference_positions()
        if p0 in rp_list:
            k = rp_list.index(p0)
            base = seq[k] if k < len(seq) else None
            bq = quals[k] if quals is not None and k < len(quals) else None
            left = k          # bases from left end
            right = len(seq) - k - 1
            cigar = r.cigarstring
            # context: reference bases around site
            ctx_start = p0 - 5
            ctx = None
            try:
                ctx = "".join(seq[rp_list.index(x)] if x in rp_list else "-" for x in range(ctx_start, p0 + 6))
            except ValueError:
                ctx = "NA"
            # mismatches vs ref? we can't without reference fasta; report NM tag
            try:
                nm = r.get_tag("NM")
            except KeyError:
                nm = None
            print(f"{name} qname={r.query_name} strand={'+' if not r.is_reverse else '-'} mapq={r.mapping_quality} cigar={cigar} querylen={len(seq)} at_k={k} base={base} bq={bq} dist_left={left} dist_right={right} NM={nm} ctx5={ctx} mate_strand={r.mate_is_reverse if r.is_paired else None} fragstart={r.reference_start}")
        else:
            try:
                nm = r.get_tag("NM")
            except KeyError:
                nm = None
            print(f"{name} qname={r.query_name} site not in aligned block cigar={cigar} NM={nm} mapq={r.mapping_quality}")
    bam.close()
