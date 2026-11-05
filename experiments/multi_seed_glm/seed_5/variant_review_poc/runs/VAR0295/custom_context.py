import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0295")
import bam_access

POS = 58886270  # 1-based
POS0 = POS - 1
CHROM = "chr11"

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def scan(bam, sample):
    alt_reads = []
    pos_counts = collections.Counter()
    alt_pos_mm = collections.Counter()
    per_read_local_mm = []
    pair_frag = collections.Counter()
    for r in bam.fetch(CHROM, POS0, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        ref = r.get_reference_sequence()
        # find base at POS0 within this read
        pairs = r.get_aligned_pairs(matches_only=True)
        base = None
        for qpos, rpos in pairs:
            if rpos == POS0:
                base = seq[qpos]
                bqpos = qpos
        if base is None:
            continue
        if base != "C":
            continue
        alt_reads.append(r)
        pair_frag[(r.reference_start, r.template_reverse if hasattr(r,'template_reverse') else r.is_reverse)] += 1
        # local mismatch context: mismatches in a +/-30bp window around POS
        refseq_local = ref
        mism = []
        if refseq_local:
            for qpos, rpos in pairs:
                if abs(rpos - POS0) <= 30 and seq[qpos] != refseq_local[rpos - r.reference_start]:
                    mism.append(rpos)
        per_read_local_mm.append((mism, base, qual[bqpos] if qual else None))
        # aggregate mismatch positions across reads to detect a neighboring variant/context artifact
        for m in mism:
            alt_pos_mm[m] += 1
    print(f"--- {sample}: alt reads seen={len(alt_reads)}")
    print("  base called at pos (with alt-C reads):", collections.Counter(x[1] for x in per_read_local_mm))
    print("  local mismatches per alt read:", [len(x[0]) for x in per_read_local_mm])
    print("  aggregated mismatch offsets rel to POS (-30..30):",
          {k - POS0: v for k, v in sorted(alt_pos_mm.items())})
    # fragment starts among alt reads incl. mate overlap proxy
    print("  distinct alt read (start,strand) combos:", len(set((r.reference_start, r.is_reverse) for r in alt_reads)))
    print("  mate coords of alt reads:", collections.Counter(r.next_reference_start for r in alt_reads))

scan(bt, "TUMOR")
scan(bn, "NORMAL")

# Also: count bases at neighboring positions in the whole tumor pileup near POS for context (ref/alt distribution)
def pileup_context(bam, sample):
    counts = {}
    for p in bam.pileup(CHROM, POS0 - 30, POS0 + 31, truncate=True, stepper="nofilter", min_base_quality=0):
        b = collections.Counter(x.alignment.query_sequence[x.query_position] if x.query_position is not None else "N" for x in p.pileups if not x.alignment.is_unmapped)
        counts[p.reference_pos] = b
    near = {k - POS0: dict(v) for k, v in sorted(counts.items()) if abs(k - POS0) <= 10}
    print(f"--- {sample} pileup context +/-10:", json.dumps(near))

pileup_context(bt, "TUMOR")
pileup_context(bn, "NORMAL")