"""Compare alt vs ref read start-position (distance to candidate) distribution."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr22"; POS0 = 23237702

def main():
    bt = bam_access.open_tumor()
    starts = {"A": [], "G": []}
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment; qp = pr.query_position
            if qp is None or aln.query_sequence is None: continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
            b = aln.query_sequence[qp].upper()
            if b not in starts: continue
            starts[b].append((aln.reference_start, aln.is_reverse,
                              min(qp, (aln.query_length or 0) - 1 - qp)))
    for b, rows in starts.items():
        d = sorted(abs(s - POS0) for s, _, _ in rows)
        le50 = sum(1 for x in d if x <= 50)
        le150 = sum(1 for x in d if x <= 150)
        print(f"candidate-base {b}: n={len(rows)} |start-cand|<=50bp: {le50} "
              f"<=150: {le150} mean={sum(d)/len(d):.0f}")
        if b == "A":
            print("  alt starts abs dist:", sorted(abs(s - POS0) for s, _, _ in rows))
        else:
            hist = collections.Counter(min(abs(s - POS0)//50, 5) for s, _, _ in rows)
            print("  ref |start-cand| histogram (50bp bins, 5=200bp+):", dict(sorted(hist.items())))
    bt.close()

if __name__ == "__main__":
    main()