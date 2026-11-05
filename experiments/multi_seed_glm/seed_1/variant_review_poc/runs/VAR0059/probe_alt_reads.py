"""Custom deep-dive on VAR0059 chr11:63614859 C>A.

Questions the stock extractor left open:
  1. Do the ALT reads carry extra mismatches clustered near the locus (misalignment)?
  2. What is the NM distribution of REF reads (baseline for comparison)?
  3. Do ALT reads' mates overlap the locus and support REF or ALT?
  4. Nearby-pileup minor-allele noise in a +/-10 bp window (context error rate).
"""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr11", 63614858  # 0-based
POS1 = POS + 1

def md_mismatches(read):
    md = read.get_tag("MD") if read.has_tag("MD") else None
    out = []
    if md:
        pos = read.reference_start
        num = ""
        for ch in md:
            if ch.isdigit():
                num += ch
            else:
                pos += int(num or 0); num = ""
                out.append((pos, read.reference_name, ch))
                pos += 1
        # trailing number ignored
    return out

def main():
    bam = open_tumor()
    reads = [r for r in bam.fetch(CHROM, POS-60, POS+60) if not r.is_unmapped]
    alts = [r for r in reads if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]
    # find alt-bearing reads at locus
    alt_reads, ref_reads = [], []
    for r in alts:
        if r.reference_start <= POS < r.reference_end:
            idx = POS - r.reference_start
            b = r.query_sequence[idx]
            (alt_reads if b == "A" else ref_reads).append(r)

    print(f"total fetched {len(reads)}; alt_reads {len(alt_reads)} ref_reads {len(ref_reads)}")

    def nm_of(rs): return sorted(r.get_tag("NM") if r.has_tag("NM") else None for r in rs)

    print("ref NM distribution:", collections.Counter(r.get_tag("NM") for r in ref_reads if r.has_tag("NM")))
    print("alt NM distribution:", collections.Counter(r.get_tag("NM") for r in alt_reads if r.has_tag("NM")))

    # MD-tag mismatch positions relative to locus for alt reads and a ref sample
    for r in alt_reads:
        mm = md_mismatches(r)
        dists = [p - POS for p, _, _ in mm if abs(p - POS) <= 15]
        print(f"\nALT read {r.query_name} strand={'-' if r.is_reverse else '+'} mapq={r.mapping_quality} "
              f"len={r.query_length} start={r.reference_start+1} NM={r.get_tag('NM') if r.has_tag('NM') else '?'}")
        print(f"  mismatches within +/-15bp of locus (offset,ref->obs?) : {dists}")
        print(f"  all MD mismatches: {mm[:20]}")
        idx = POS - r.reference_start
        qs = r.query_qualities
        print(f"  locus base A qual={qs[idx]}; neighbors qual={[int(q) for q in qs[max(0,idx-3):idx+4]]}")
        # mate info
        try:
            mate = bam.mate(r)
            mmm = "?"
            if mate and not mate.is_unmapped and mate.reference_start <= POS < mate.reference_end:
                midx = POS - mate.reference_start
                mmm = mate.query_sequence[midx]
            if mate is None or mate.is_unmapped:
                print("  mate: unmapped or missing")
            else:
                mstrand = "-" if mate.is_reverse else "+"
                print(f"  mate: {mate.reference_name}:{mate.reference_start+1} strand={mstrand} locusbase={mmm}")
        except Exception as e:
            print(f"  mate lookup failed: {e}")

    # ref-read MD mismatch count within +/-15 of locus, baseline
    near = 0
    n_with = 0
    for r in ref_reads[:60]:
        mm = md_mismatches(r)
        d = [p - POS for p, _, _ in mm if abs(p - POS) <= 15]
        if d: near += len(d); n_with += 1
    print(f"\nref reads with >=1 MD mismatch within +/-15bp: {n_with}/{len(ref_reads)} (total {near})")

    # window context: pileup minor alleles +/-10bp
    print("\nnon-ref minor alleles in +/-10bp window (all primary reads):")
    for p in range(POS-10, POS+11):
        cnt = collections.Counter()
        for r in alts:
            if r.reference_start <= p < r.reference_end:
                idx = p - r.reference_start
                cnt[r.query_sequence[idx]] += 1
        tot = sum(cnt.values())
        if tot:
            top, n = cnt.most_common(1)[0]
            others = {b: c for b, c in cnt.items() if b != top}
            if others:
                print(f"  pos {p+1}: total {tot} top {top} others {others}")

    # normal alt check across window
    nb = open_normal()
    nreads = [r for r in nb.fetch(CHROM, POS, POS+1) if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]
    ncnt = collections.Counter()
    for r in nreads:
        if r.reference_start <= POS < r.reference_end:
            ncnt[r.query_sequence[POS - r.reference_start]] += 1
    print(f"\nNORMAL locus bases: {dict(ncnt)}")

if __name__ == "__main__":
    main()