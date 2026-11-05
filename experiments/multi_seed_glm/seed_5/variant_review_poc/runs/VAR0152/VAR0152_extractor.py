"""Extra read-level features for VAR0152 chr17:17903638 T>G.

Copied ideas from shared extract_pileup_features.py; adds:
  - identities of non-ref/non-alt bases at site (tumor+normal)
  - per-alt-read full tag view (NM, MQ, cigar, twin flag) and fragment overlap
  - local mismatch context in +/- 30bp and mismatch base profile on alt reads
  - alt-support if we allow lower window: alt bases at pos+-1 neighbors (context)
"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections, statistics, json

CHROM, POS, REF, ALT = "chr17", 17903638, "T", "G"
POS0 = POS - 1

def pileup_stats(f, label):
    counts = collections.Counter()
    read_rows = []
    fwd_ref = rev_ref = fwd_alt = rev_alt = 0
    for pread in f.pileup(CHROM, POS0, POS0 + 1, truncate=True,
                          stepper="nofilter", min_base_quality=0):
        if pread.reference_pos != POS0:
            continue
        for r in pread.pileups:
            aln = r.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            if r.is_del or r.is_refskip:
                counts["del/skip"] += 1
                continue
            base = r.alignment.query_sequence[r.query_position]
            counts[base] += 1
            if base == ALT:
                if aln.is_reverse:
                    rev_alt += 1
                else:
                    fwd_alt += 1
            elif base == REF:
                if aln.is_reverse:
                    rev_ref += 1
                else:
                    fwd_ref += 1
            read_rows.append({
                "sample": label, "qname": aln.query_name,
                "base": base, "mq": aln.mapping_quality,
                "bq": aln.query_qualities[r.query_position],
                "strand": "-" if aln.is_reverse else "+",
                "is_proper": aln.is_proper_pair,
                "start": aln.reference_start,
                "tags": {t[0]: t[1] for t in aln.get_tags()},
            })
    return counts, read_rows, (fwd_ref, rev_ref, fwd_alt, rev_alt)

def main():
    out = {}
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        f = opener()
        counts, rows, strands = pileup_stats(f, label)
        alt_rows = [r for r in rows if r["base"] == ALT]
        starts = [r["start"] for r in alt_rows]
        # neighbor context: reads' alt bases are checked at +-1 for shared local error
        nb_counts_fwd = collections.Counter()
        nb_counts_rev = collections.Counter()
        for p in range(POS0 - 10, POS0 + 11):
            for pread in f.pileup(CHROM, p, p + 1, truncate=True,
                                  stepper="nofilter", min_base_quality=0):
                if pread.reference_pos != p:
                    continue
                for r in pread.pileups:
                    if r.alignment.is_unmapped or r.alignment.is_secondary or r.alignment.is_supplementary:
                        continue
                    if r.is_del or r.is_refskip:
                        continue
                    try:
                        b = r.alignment.query_sequence[r.query_position]
                    except IndexError:
                        continue
                    if b == ALT:
                        (nb_counts_fwd if not r.alignment.is_reverse else nb_counts_rev)[p - POS0] += 1
        out[label] = {
            "base_counts": dict(counts),
            "strands_ref_fwd_rev": strands[0:2],
            "strands_alt_fwd_rev": strands[2:4],
            "alt_reads": alt_rows,
            "alt_distinct_starts": len(set(starts)),
            "neighbor_T_fractions": {"fwd": dict(nb_counts_fwd), "rev": dict(nb_counts_rev)},
        }
        f.close()
    print(json.dumps(out, indent=1, default=str))

if __name__ == "__main__":
    main()