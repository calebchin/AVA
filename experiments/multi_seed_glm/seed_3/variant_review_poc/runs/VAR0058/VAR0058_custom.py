import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

CHROM, POS, REF, ALT = "chr4", 72678009, "G", "T"
VPOS0 = POS - 1  # 0-based

def local_view(fh, label):
    # gather reads overlapping the locus, look at mismatches within +/- 5bp context
    alt_rows = []
    ref_mis_profile = collections.Counter()
    rl = None
    for r in fh.fetch(CHROM, VPOS0 - 1, VPOS0 + 1):
        if r.is_unmapped or r.mapping_quality < 1:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        pos0 = VPOS0
        for qp, rp, base in r.get_aligned_pairs(matches_only=True, with_seq=True):
            pass
        pairs = r.get_aligned_pairs(matches_only=True)
        # find query index aligning to the variant
        vi = None
        for qp, rp in pairs:
            if rp == pos0:
                vi = qp
                break
        if vi is None:
            continue
        base = seq[vi]
        bq = quals[vi]
        ldist = vi
        rdist = len(seq) - 1 - vi
        if rl is None:
            rl = len(seq)
        # count mismatches vs ref in a +/-5bp window around the variant on this read
        winspec = []
        for qp, rp in pairs:
            if rp is not None and abs(rp - pos0) <= 5:
                winspec.append((qp, rp, base))
        if base == ALT:
            alt_rows.append(dict(qname=r.query_name, strand="+" if not r.is_reverse else "-",
                                 rl=len(seq), ldist=ldist, rdist=rdist, bq=int(bq),
                                 mq=r.mapping_quality,
                                 start=r.reference_start, cigar=r.cigarstring,
                                 has_mate=r.next_reference_start is not None))
        else:
            mism = 0
            for qp, rp in pairs:
                pass
    return alt_rows, rl

tumor = open_tumor()
alt_rows, rl_t = local_view(tumor, "tumor")
print("read length:", rl_t)
print("n alt reads:", len(alt_rows))
for row in alt_rows:
    print(row)

# mismatch burden within +/-5bp window for ALT vs REF reads in tumor
def window_mism(fh, window=5):
    alt_mm, ref_mm = [], []
    for r in fh.fetch(CHROM, VPOS0 - 1, VPOS0 + 1):
        if r.is_unmapped:
            continue
        if r.get_aligned_pairs(matches_only=True) is None:
            continue
        ref = r.get_reference_sequence()  # may raise in old pysam; fallback below
        return alt_mm, ref_mm, ref
    return alt_mm, ref_mm, None

def window_mismatch_counts(fh, window=5):
    """Count per-read mismatches in +/-window around variant using MD tag or CIGAR."""
    alt_mm, ref_mm = [], []
    for r in fh.fetch(CHROM, VPOS0 - 1, VPOS0 + 1):
        pairs = r.get_aligned_pairs(matches_only=True)
        vi = None
        for qp, rp in pairs:
            if rp == VPOS0:
                vi = qp
                break
        if vi is None:
            continue
        tags = r.get_tags()
        md = None
        for t, v in tags:
            if t == "MD":
                md = v
                break
        seq = r.query_sequence
        # total mismatches on read = sum over MD numeric tokens + deletions(I/M ops)
        total_mm = 0
        if md:
            n_num = 0
            for ch in md:
                if ch.isdigit():
                    n_num = n_num * 10 + int(ch)
                elif ch.isalpha():
                    total_mm += 1
                    n_num = 0
                elif ch == "^":
                    n_num = 0
        # mismatches inside +/-5 window of variant using reference coordinates
        # rebuild via MD is complex; approximate with local base comparison against ref base we know:
        # count positions in window where MD implied mismatch occurs -> use paired alignment + known ref
        # simpler: count mismatches in window by comparing to MD walk
        win_mm = None
        if md:
            # walk MD to compute mismatch ref positions
            idx = 0
            rp = r.reference_start
            mism_pos = []
            i = 0
            num = 0
            while i < len(md):
                ch = md[i]
                if ch.isdigit():
                    num = num * 10 + int(ch)
                    i += 1
                    if i == len(md) or not md[i].isdigit():
                        rp += num
                        num = 0
                elif ch == "^":
                    j = i + 1
                    dels = ""
                    while j < len(md) and md[j].isalpha():
                        dels += md[j]
                        j += 1
                    rp += len(dels)
                    i = j
                else:
                    mism_pos.append(rp)
                    rp += 1
                    i += 1
            alt_set = {p for p in mism_pos if abs(p - VPOS0) <= window}
            win_mm = len(alt_set) - (VPOS0 in mism_pos and 1 or 0)
            # careful: variant itself may be counted
            win_mm_incl = len([p for p in mism_pos if abs(p - VPOS0) <= window])
            if seq[vi] == ALT:
                win_mm = win_mm_incl - 1
            else:
                win_mm = win_mm_incl
        if seq[vi] == ALT:
            alt_mm.append((total_mm, win_mm if win_mm is not None else -1))
        else:
            ref_mm.append((total_mm, win_mm if win_mm is not None else -1))
    return alt_mm, ref_mm

alt_mm, ref_mm = window_mismatch_counts(tumor)
print("TUMOR alt reads (total_mm, mm_in_+/-5bp):", alt_mm)
import statistics
if ref_mm:
    ws = [w for _, w in ref_mm if w >= 0]
    ts = [t for t, _ in ref_mm]
    print("TUMOR ref reads n=%d window_mm_mean=%.3f totalsum=%d frac_with_window_mm=%.3f" %
          (len(ref_mm), statistics.mean(ws) if ws else -1, sum(ts), len([1 for _, w in ref_mm if w > 0]) / len(ref_mm)))
tumor.close()

# Normal: check for any low-level alt reads with a looser base-quality threshold
normal = open_normal()
lowalt = 0
tot = 0
for r in normal.fetch(CHROM, VPOS0 - 1, VPOS0 + 1):
    pairs = r.get_aligned_pairs(matches_only=True)
    for qp, rp in pairs:
        if rp == VPOS0:
            tot += 1
            if r.query_sequence[qp] == ALT:
                lowalt += 1
            break
print("NORMAL total=%d alt_any=%d" % (tot, lowalt))
normal.close()