import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr11", 1873866  # 0-based
out = {"tumor": [], "normal": []}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    recs = []
    for r in fh.fetch(CHROM, POS, POS + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # position within read
        blocks = r.get_blocks()
        offset = None
        pos_cursor = r.reference_start
        qi = 0
        for b0, b1 in blocks:
            if b0 <= POS < b1:
                offset = qi + (POS - b0)
                break
            qi += (b1 - b0)
        altbase = seq[offset] if offset is not None and offset < len(seq) else None
        bq = int(qual[offset]) if offset is not None and qual is not None and offset < len(qual) else None
        recs.append({
            "sample": name,
            "qname": r.query_name,
            "flag": r.flag,
            "is_read1": r.is_read1,
            "mate_start": r.next_reference_start,
            "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality,
            "start": r.reference_start,
            "end": r.reference_end,
            " cigarlen": r.infer_query_length(),
            "read_len": len(seq),
            "end_dist": (r.reference_end - 1 - POS) if not r.is_reverse else (POS - r.reference_start),
            "alt_base": altbase,
            "alt_bq": bq,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
        })
    out[name] = recs
    # also count alt-supporting bases per molecule (name) and overlapping mates
fh.close() if False else None

print(json.dumps(out, indent=1))