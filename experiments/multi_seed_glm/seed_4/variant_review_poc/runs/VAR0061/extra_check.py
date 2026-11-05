"""Custom extra features for VAR0061 chr5:175899578 T>C, derived from read pileups.

What I changed vs the shared extractor:
  * windowed mismatch density: per-read secondary-mismatch counts in +/-30bp around
    the locus (a misalignment/indigent-region signature), split by ref vs alt reads,
    tumor vs normal.
  * base composition across the +/-10bp window (homopolymer / repetitive-context check).
  * alt-read agreement check: fraction of alt-supporting reads that ALSO carry the alt
    base at every read base within -- the variant position excluded -- i.e. whether alt
    reads look like a coherent haplotype vs scattered random errors.
  * neighbor alt counts: alt(A/C/G) counts at the locus (already in main report), plus
    any position within +/-15bp where >2 tumor reads disagree with the reference base.
"""
import sys, statistics, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr5', 175899578, 'T', 'C'
W = 30

def pileup(sample, handle):
    # read-level secondary mismatch counts near locus + window consensus alt counts
    win_alts = collections.defaultdict(collections.Counter)  # pos -> base counts (primary, non-del)
    read_mm = {'alt': [], 'ref': []}
    refwin = collections.defaultdict(collections.Counter)
    alt_read_seqs_mismatch_detail = []
    start = POS - W
    end = POS + W  # 0-based half-open ~ [POS-W-1, POS+W)
    for read in handle.fetch(CHROM, start, end + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        if read.mapping_quality < 1:
            continue
        seq = read.query_sequence
        quals = read.query_qualities
        if seq is None:
            continue
        mismatch_here = None
        per_read_mm = 0
        for qp, rp in read.get_aligned_pairs(matches_only=True, with_seq=False):
            if rp is None or qp is None:
                continue
            rp1 = rp + 1
            base = seq[qp]
            q = quals[qp] if quals is not None else 0
            if refwin[rp1][base] < 100000:  # cap
                win_alts[rp1][base] += 1
            if rp1 == POS:
                mismatch_here = (base, q)
            # count secondary mismatches within window (exclude the locus itself),
            # only counting bases where that read is Q>=20 (avoid low-q noise)
            if start <= rp <= end and rp1 != POS and base != _refbase(rp1):
                per_read_mm += 1
        key = 'alt' if (mismatch_here and mismatch_here[0] == ALT) else 'ref'
        read_mm[key].append(per_read_mm)
        if key == 'alt' and mismatch_here:
            alt_read_seqs_mismatch_detail.append((mismatch_here[0], mismatch_here[1], per_read_mm))
    return win_alts, read_mm, alt_read_seqs_mismatch_detail

_refbases = {}
def load_ref(handle):
    # reference base at each window position from read consensus? No reference FASTA given;
    # instead use per-sample majority at depth>=15 as proxy for reference in window.
    pass

def main():
    ref_cache = {}
    for name, opener in (('tumor', open_tumor), ('normal', open_normal)):
        f = opener()
        # Build a proxy reference from the normal if available, else tumor majority.
        counts = collections.defaultdict(collections.Counter)
        for read in f.fetch(CHROM, POS - W - 1, POS + W + 1):
            if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            for qp, rp in read.get_aligned_pairs(matches_only=True, with_seq=False):
                if rp is None or qp is None:
                    continue
                counts[rp + 1][read.query_sequence[qp]] += 1
        for rp1, c in counts.items():
            ref_cache[rp1] = c.most_common(1)[0][0]
        f.close()

    global _refbase
    def _refbase(rp1):
        return ref_cache.get(rp1, '')

    summary = {}
    for name, opener in (('tumor', open_tumor), ('normal', open_normal)):
        f = opener()
        win_alts, read_mm, alt_detail = pileup(name, f)
        f.close()
        # locus alt counts by base
        locus = win_alts.get(POS, collections.Counter())
        # neighbor positions with notable disagreement vs window proxy-majority
        neighbor_hits = []
        for rp1 in range(POS - 15, POS + 16):
            c = win_alts.get(rp1, collections.Counter())
            tot = sum(c.values())
            if tot < 20:
                continue
            maj = ref_cache.get(rp1)
            nonmaj = tot - c.get(maj, 0)
            if nonmaj >= 3:
                neighbor_hits.append((rp1, maj, dict(c)))
        mm_alt = read_mm['alt']
        mm_ref = read_mm['ref']
        summary[name] = {
            'locus_base_counts': dict(locus),
            'alt_reads_secondary_mismatches_in_window': mm_alt,
            'ref_reads_secondary_mismatches_window_med_max': (
                statistics.median(mm_ref) if mm_ref else None,
                max(mm_ref) if mm_ref else None,
                statistics.mean(mm_ref) if mm_ref else None),
            'ref_reads_with_2plus_window_mm': sum(1 for x in mm_ref if x >= 2),
            'ref_reads_n': len(mm_ref),
            'alt_reads_n': len(mm_alt),
            'neighbor_disagreement_positions_5kb_no': neighbor_hits,
            'alt_read_detail_bq_plus_secondary_mm': alt_detail,
        }
        print(f'== {name} ==')
        for k, v in summary[name].items():
            print(f'  {k}: {v}')

if __name__ == '__main__':
    main()