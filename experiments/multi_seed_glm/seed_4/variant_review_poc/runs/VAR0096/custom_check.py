import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

import pysam

CHROM = "chr17"
POS = 52606256  # 1-based
P0 = POS - 1    # 0-based

WIN = 40

def main():
    for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
        f = opener()
        print(f"=== {label} ===")
        for read in f.fetch(CHROM, P0 - WIN, P0 + WIN + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if not (read.reference_start <= P0 < read.reference_end):
                continue
            seq = read.query_sequence
            qual = read.query_qualities
            # position of the variant base within the read
            base = "?"; bq = None
            # get aligned pairs in window
            mism = []
            alt_here = ""
            for qp, rp in read.get_aligned_pairs(matches_only=True):
                if rp is None or qp is None:
                    continue
                if rp == P0:
                    base = seq[qp]
                    bq = int(qual[qp]) if qual is not None else None
                    alt_here = base
                if abs(rp - P0) <= WIN:
                    mism.append((rp + 1, seq[qp]))
            if alt_here == "A":
                kind = "ALT"
            else:
                kind = "ref"
            mism_str = " ".join(f"{p}{b}" for p, b in mism if b != "=" and b not in ("A","C","G","T")) if False else None
            # count non-reference mismatches by comparing to ref at each aligned pos using md? use NM tag positions
            tags = dict(read.get_tags())
            nm = tags.get("NM", "?")
            md = tags.get("MD", "")
            print(f"{kind} start={read.reference_start+1} end={read.reference_end} strand={'+' if not read.is_reverse else '-'} mapq={read.mapping_quality} varbase={base} bq={bq} NM={nm} MD={md[:40]} dup={read.is_duplicate}")
        f.close()

if __name__ == "__main__":
    main()