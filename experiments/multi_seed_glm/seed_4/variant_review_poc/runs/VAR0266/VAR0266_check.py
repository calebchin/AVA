# Custom check for VAR0266: inspect alt-supporting reads at chr2:187136069 (A>C)
# flags, mate info, and full per-read context; also scan neighbors for context.
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 187136069, "A", "C"
pos0 = POS - 1

def summarize(bam, label):
    hits = []
    for r in bam.fetch(CHROM, pos0, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        b = None
        if r.reference_start <= pos0 < r.reference_end:
            b = r.query_sequence[r.query_alignment_start + (pos0 - r.reference_start)]
        if b is not None and b.upper() == ALT:
            hits.append((r.query_name, r.flag, r.reference_start + 1,
                         r.next_reference_start + 1 if r.next_reference_start > 0 else -1,
                         r.mapping_quality, r.query_qualities[pos0 - r.reference_start] if r.query_qualities is not None else None,
                         r.is_duplicate, r.is_proper_pair))
    print(f"== {label}: {len(hits)} ALT reads ==")
    for h in hits:
        name, flag, start1, mstart, mq, bq, dup, proper = h
        print(f"  {name} flag={flag} start={start1} mate={mstart} MQ={mq} BQ={bq} dup={dup} proper_pair={proper}")

# also count total fragments whose start positions near locus for a duplicate-stack sense
summarize(open_tumor(), "TUMOR")
summarize(open_normal(), "NORMAL")