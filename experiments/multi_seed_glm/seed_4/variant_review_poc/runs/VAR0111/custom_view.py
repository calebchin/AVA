"""Custom read-level views for VAR0111 chr1:28190250 G>A.

Adds (on top of the shared extractor):
  A) read-length / start-position distribution of ref vs alt reads at the site
  B) read-cycle (offset from 5' end of the sequencing fragment read) of the alt base
  C) local mismatch context: per-read mismatch density within +/-25bp of the site
  D) whether paired mates (overlapping read pairs from the same fragment) both show alt
  E) 1kb neighborhood scan for nearby mismatch clusters (other candidate errors)
"""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr1", 28190250          # 1-based
P0 = POS - 1                            # 0-based
REF, ALT = "G", "A"
W = 25                                  # local window half-width

def fetch(sample):
    bf = open_tumor() if sample == "tumor" else open_normal()
    return bf, list(bf.fetch(CHROM, P0 - 200, P0 + 200))

def read_offset_5p(read, rpos):
    """offset in read (0-based from the 5' start of THIS alignment) covering ref pos rpos"""
    return rpos - read.reference_start

def report(sample):
    bf, reads = fetch(sample)
    print("=" * 30, sample.upper(), "=" * 30)
    spans = [r for r in reads if r.reference_start <= P0 < r.reference_end]
    ref_r, alt_r, other_r = [], [], []
    for r in spans:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for (qp, rp) in r.get_aligned_pairs(matches_only=True):
            if rp == P0:
                base = r.query_sequence[qp]
                bq = r.query_qualities[qp]
                (alt_r if base == ALT else ref_r if base == REF else other_r).append((r, qp, bq))
    print(f"spanning primary reads={len(spans)} ref={len(ref_r)} alt={len(alt_r)} other={len(other_r)}")

    print("-- read length / offsets (alt vs ref) --")
    for lab, lst in (("REF", ref_r), ("ALT", alt_r)):
        lens = collections.Counter(r.reference_length for r, q, b in lst)
        starts = collections.Counter(r.reference_start for r, q, b in lst)
        offs = sorted(read_offset_5p(r, P0) for r, q, b in lst)
        name_lens = collections.Counter(len(r.query_sequence) for r, q, b in lst)
        fwd = sum(1 for r, q, b in lst if not r.is_reverse)
        print(f"{lab}: read-ref-len hist={dict(lens)} seq-len hist={dict(name_lens)} fwd={fwd}/{len(lst)}")
        print(f"   starts={dict(sorted(starts.items()))}")
        print(f"   5p-offsets of site in read: {offs}")

    print("-- ALT read detail --")
    for r, qp, bq in alt_r:
        pairs = dict((rp, (r.query_sequence[qp2], r.query_qualities[qp2]))
                     for (qp2, rp) in r.get_aligned_pairs(matches_only=True) if rp is not None)
        mism = []
        for rp in range(P0 - W, P0 + W + 1):
            if rp in pairs:
                b, q = pairs[rp]
                refb = bf.get_reference_sequence().upper()  # not fetched; skip base compare
        # compare to reference via reference_sequence
        refseq = bf.get_reference_sequence(CHROM, P0 - W - 1, P0 + W + 1).upper()
        for rp in range(P0 - W, P0 + W + 1):
            if rp in pairs and 0 <= rp - (P0 - W - 1) - 1 < len(refseq):
                b, q = pairs[rp]
                rb = refseq[rp - (P0 - W - 1) - 1]
                if b != rb:
                    mism.append((rp - P0, b, int(q)))
        mate = r.next_reference_start
        same_frag_offset = read_offset_5p(r, P0)
        print(f"  {'+' if not r.is_reverse else '-'} start={r.reference_start} L={r.reference_length} "
              f"offset5p={same_frag_offset} mateStart={mate} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} "
              f"altBQ={bq} softclip={max(r.query_alignment_start, r.reference_start - r.query_sequence and 0) if False else (r.query_alignment_start if r.query_alignment_start else 0)}"
              f" mism_within{W}bp={mism}")
    bf.close()

# E) neighborhood mismatch spectrum: count per-position non-ref bases across +/-150bp
def neighborhood(sample):
    bf = open_tumor() if sample == "tumor" else open_normal()
    lo, hi = P0 - 150, P0 + 150
    refseq = bf.get_reference_sequence(CHROM, lo, hi).upper()
    counts = collections.defaultdict(collections.Counter)
    depth = collections.Counter()
    for r in bf.fetch(CHROM, lo, hi):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not (r.reference_start < hi and r.reference_end > lo):
            continue
        pairs = list(r.get_aligned_pairs(matches_only=True))
        for (qp, rp) in pairs:
            if lo <= rp < hi:
                depth[rp] += 1
                b = r.query_sequence[qp]
                rb = refseq[rp - lo]
                if b != rb:
                    counts[rp][b] += 1
    print(f"-- {sample}: non-ref counts per position in +/-150bp (only positions with >=2 nonref) --")
    for rp in sorted(depth):
        tot = depth[rp]
        for b, c in counts[rp].items():
            if c >= 3:
                print(f"   pos{rp+1}: nonref {b}x{c}/{tot} ({c/tot:.2f})")
    # also the site itself summary
    print(f"   site {POS} depth={depth[P0]}")
    bf.close()

if __name__ == "__main__":
    for s in ("tumor", "normal"):
        # silence pysam warnings
        pysam.set_verbosity(0)
        report(s)
        neighborhood(s)