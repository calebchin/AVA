import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 57956026, "A", "G"  # 0-based for pysam

def probe(name, handle):
    print(f"===== {name} =====")
    mism_pos = []  # (strand, offset_from_read_start_along_ref, read_end_distance, mismatches list)
    per_read = []
    for read in handle.fetch(CHROM, POS-5, POS+5):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        if not (read.reference_start <= POS < read.reference_end):
            continue
        seq, quals = read.query_sequence, read.query_qualities
        pairs = read.get_aligned_pairs(matches_only=False)
        # map reference pos -> (query idx, quality)
        refmap = {p[1]: (p[0], quals[p[0]]) for p in pairs if p[1] is not None and p[0] is not None}
        qi, q = refmap.get(POS, (None, None))
        mismatches = []
        for rp, (qi_, q_) in refmap.items():
            if seq[qi_] != "A" and rp != POS: pass
        # real mismatch enumeration
        for rp, (qi_, q_) in refmap.items():
            if "N" in read.cigarstring: pass
            mismatch_bases = None
        # simpler: use aligned pairs without matches_only to find ref/query base disagreement
        for p in pairs:
            if p[0] is None or p[1] is None:
                continue
            rp = p[1]; qi_ = p[0]
            if refmap.get(rp) is None:
                continue
        # enumerate mismatches via get_aligned_pairs(m) with md not available; do it manually
        mism = []
        refseq_probe = {}
        for p in read.get_aligned_pairs():
            if p[0] is None or p[1] is None: continue
        # build using query against reference base we can't get directly; compare with pairs where both aligned and base != ref base requires ref sequence; approximate with MD tag if present
        md = read.get_tag("MD") if read.has_tag("MD") else None
        per_read.append({
            "strand": "-" if read.is_reverse else "+",
            "ref_start": read.reference_start,
            "cigar_len": read.infer_read_length(),
            "read_len": read.query_length,
            "bq_at_site": q,
            "mapq": read.mapping_quality,
            "md": md,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "softclip": read.cigartuples and sum(l for op,l in read.cigartuples if op==4) or 0,
            "seq_at_site": seq[qi] if qi is not None else None,
        })
    # print those with non-ref base at site
    for r in per_read:
        print(r)

probe("TUMOR", open_tumor())
probe("NORMAL", open_normal())
