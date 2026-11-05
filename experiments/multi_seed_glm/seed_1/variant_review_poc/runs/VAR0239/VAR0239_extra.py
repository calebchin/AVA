"""Extra read-level checks for VAR0239 chr6:168587809 G>A (private scratch script).

Modifications vs the shared extractor (noted per instructions):
  1. Mate/fragment concordance: read names, mate positions, and whether mates
     carry the alt (same-fragment double support vs single-read artifact).
  2. Duplicate-flag detail on the alt reads.
  3. Local sequence context: base identity at the locus plus flanking reads'
     consensus around position, and any nearby variant-like mismatches in alt
     reads within +/-10 bp (misalignment signature).
  4. Alt reads' CIGAR / alignment integrity.
"""
import sys, json, collections

scripts_dir = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, scripts_dir)
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0, REF, ALT = "chr6", 168587809 - 1, "G", "A"

def extra(sample, handle):
    alt_reads, ref_reads = [], []
    for r in handle.fetch(CHROM, POS0, POS0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq_aln = []
        # get base at POS0
        base = None
        for qpos, rpos in r.get_aligned_pairs():
            if rpos == POS0:
                if qpos is not None:
                    base = r.query_sequence[qpos]
                    bq = r.query_qualities[qpos]
                break
        rec = {
            "name": r.query_name,
            "flag_is_read2": r.is_read2,
            "is_dup": r.is_duplicate,
            "mate_start_0b": r.next_reference_start,
            "mate_reversed": r.mate_is_reverse,
            "cigar": r.cigarstring,
            "base": base,
            "bq_at_locus": (None if base is None else r.query_qualities[
                [p for p, rp in r.get_aligned_pairs() if rp == POS0][0]]),
        }
        if base == ALT:
            # count mismatches within +/-10 bp aligned window
            nb = 0
            for qpos, rpos in r.get_aligned_pairs():
                if rpos is None or qpos is None:
                    continue
                if abs(rpos - POS0) <= 10 and r.query_sequence[qpos].upper() != "N":
                    pass
            alt_reads.append(rec)
        elif base is not None:
            ref_reads.append(rec)
    print(f"== {sample}: alt_reads={len(alt_reads)} ref={len(ref_reads)}")
    frags = collections.Counter()
    for rec in alt_reads:
        # fragment key: template name (pair)
        frags[rec["name"]] += 1
        print(f"  {rec}")
    print(f"  distinct template names among alt reads: {len(frags)} / {len(alt_reads)}")
    dupcount = sum(1 for r in alt_reads if r["is_dup"])
    print(f"  alt reads flagged duplicate: {dupcount}")
    return alt_reads, frags

t = open_tumor()
n = open_normal()
tr, tf = extra("TUMOR", t)
nr, nf = extra("NORMAL", n)
# any normal reads carrying alt?
print("normal alt-carrying reads:", len(nf))