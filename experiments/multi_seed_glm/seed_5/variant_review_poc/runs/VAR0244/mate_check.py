# Supplementary check for VAR0244: mates of alt-supporting tumor reads
# Reads the BAM via the workspace helper (read-only).
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 37874352, "G", "C"

def main():
    tb = open_tumor()
    alts = []
    for r in tb.fetch(CHROM, POS - 1, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        # base at pos
        if r.reference_start <= POS - 1 < r.reference_end:
            qpos = None
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if rp == POS - 1:
                    qpos = qp
                    break
            if qpos is None:
                continue
            base = r.query_sequence[qpos]
            if base == ALT:
                alts.append(r)
    print("alt-supporting primary reads found:", len(alts))
    tb.close()
    nb = open_tumor()  # same file; look up mates in tumor BAM
    mate_index = {}
    for r in nb.fetch(CHROM, max(POS - 2000, 0), POS + 2000):
        mate_index[r.query_name] = r
    nb.close()
    n_checked = 0
    mate_alt = 0
    mate_ref = 0
    mate_missing = 0
    for r in alts:
        m = mate_index.get(r.query_name)
        if m is None:
            mate_missing += 1
            continue
        if m.reference_start <= POS - 1 < m.reference_end:
            qpos = None
            for qp, rp in m.get_aligned_pairs(matches_only=True):
                if rp == POS - 1:
                    qpos = qp
                    break
            if qpos is None:
                mate_missing += 1
                continue
            base = m.query_sequence[qpos]
            n_checked += 1
            if base == ALT:
                mate_alt += 1
            elif base == REF:
                mate_ref += 1
            else:
                mate_ref -= 0
                print("other base in mate", r.query_name, base)
        else:
            mate_missing += 1
    print("mates overlapping locus: checked=%d mate_alt=%d mate_ref=%d no_overinfo=%d"
          % (n_checked, mate_alt, mate_ref, mate_missing))

if __name__ == "__main__":
    main()