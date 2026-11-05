import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos, ref, alt = "chr5", 175899578, "T", "C"
idx = pos - 1

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    print(f"=== {name} ===")
    for r in fh.fetch(chrom, idx, idx + 1):
        if r.mapping_quality == 0 or r.is_secondary or r.is_supplementary:
            pass
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        off = idx - r.reference_start
        if off < 0 or off >= len(seq):
            continue
        qual = r.query_qualities
        b = seq[off]
        if b == alt:
            mate = fh.mate(r)
            print(f"ALT {r.query_name} strand={'+' if not r.is_reverse else '-'} BQ={qual[off] if qual else '?'} MQ={r.mapping_quality} NM={r.get_tag('NM') if r.has_tag('NM') else '?'} cigar={r.cigarstring} start={r.reference_start} dup={r.is_duplicate} mateMQ={mate.mapping_quality if mate else '?'} mateStart={mate.reference_start if mate else '?'} tlen={r.template_length} len={r.query_length} end_dist={min(off, len(seq)-1-off)}")
    # base-quality profile of ref bases at this position (context of reference stack)
    bqs = []
    for r in fh.fetch(chrom, idx, idx + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_sequence is None:
            continue
        off = idx - r.reference_start
        if 0 <= off < len(r.query_sequence) and r.query_sequence[off] == ref and r.query_qualities:
            bqs.append(r.query_qualities[off])
    bqs.sort()
    print(f"ref BQ n={len(bqs)} min={bqs[0] if bqs else None} p10={bqs[max(0,len(bqs)//10)] if bqs else None} median={bqs[len(bqs)//2] if bqs else None}")
    # reads overlapping window for start-spread of alt fragments / local noise
    print()