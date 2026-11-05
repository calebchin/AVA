"""Custom read-level view for VAR0327 chr5:77993444 C>G.
Adds: MD-derived mismatch positions, second-mismatch haplotype check,
window pileup of non-ref bases, normal NM distribution.
"""
import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr5", 77993444  # 1-based
POS0 = POS - 1

def md_mismatches(read):
    """Return list of 0-based reference offsets (relative to read reference_start)
    of mismatched positions from the MD tag. None if no MD tag."""
    md = read.get_tag("MD") if read.has_tag("MD") else None
    if md is None:
        return None
    out = []
    i = 0
    num = ""
    # MD: numbers = matches, letters = mismatches, ^ = deletion
    refpos = read.reference_start
    k = read.cigar  # need alignment mapping; simple approach: use get_aligned_pairs? MD numbers count ref positions consumed except deletions are marked separately
    # Build ref-consumed offsets: walk MD directly, deletions handled by ^N
    n = len(md)
    idx = 0
    cur = 0  # ref offset within read's ref span (excluding deletions handled separately)
    dels = 0
    while idx < n:
        c = md[idx]
        if c.isdigit():
            num += c
            idx += 1
            continue
        if num:
            cur += int(num)
            num = ""
        if c == "^":
            j = idx + 1
            while j < n and md[j].isalpha():
                j += 1
            dels += 1
            idx = j
            continue
        # mismatch letter
        out.append(cur + dels)  # offset in ref coords counting deletions? need care
        cur += 1
        idx += 1
    if num:
        cur += int(num)
    return out

# Actually simpler & accurate: use read.get_aligned_pairs and compare with reference
# but we may not have a reference fasta. Use MD + cigar walk properly.

def md_mismatches2(read):
    md = read.get_tag("MD") if read.has_tag("MD") else None
    if md is None:
        return None
    # walk cigar in parallel: MD covers positions of the ref where matches/mismatches occur, deletions excluded (marked ^).
    # Build list of ref-forward offsets where M/=/X ops occur (deletions consume ref but MD skips them via ^).
    # We walk MD accumulating ref positions, and when we hit a mismatch letter, that's a ref position that IS aligned (M).
    # To convert MD index space -> read ref start offsets, we need to track deletions encountered in MD (^N consumes ref but not MD match space? no: ^N is part of MD string; numbers around it skip? MD spec: '0C5G0' etc; deletion '10^AC3').
    # In MD, deletions are separate tokens; numbers before/after count matching ref positions on either side. Deletion consumes ref length len(N).
    mismatch_ref_offsets = []
    i = 0
    cur = 0  # ref offset (0-based from reference_start, INCLUDING deleted ref bases)
    num = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num = num * 10 + int(c)
            i += 1
            continue
        cur += num
        num = 0
        if c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha():
                j += 1
            cur += (j - i - 1)
            i = j
            continue
        mismatch_ref_offsets.append(cur)
        cur += 1
        i += 1
    return [read.reference_start + o for o in mismatch_ref_offsets]

def window_pileup(bam, label, start, end):
    counts = collections.Counter()
    ref_counts = collections.Counter()
    for col in bam.pileup(CHROM, start, end, stepper="nofilter", min_baseq=0, min_mq=0, truncate=False):
        rp = col.reference_pos
        if rp < start or rp >= end:
            continue
        for r in col.pileups:
            if r.is_del or r.is_refskip:
                counts[(rp, "-")] += 1
                continue
            b = r.alignment.query_sequence[r.query_position]
            counts[(rp, b)] += 1
            ref_counts[rp] += 1
    out = {}
    for rp in sorted(set(p for p, _ in counts) | set(ref_counts)):
        d = ref_counts[rp]
        if d == 0:
            continue
        base_counts = {b: counts.get((rp, b), 0) for b in "ACGT-"}
        nonref = sum(v for b, v in base_counts.items() if b != "-")  # placeholder
        out[rp] = (d, base_counts)
    return out

for bam, label in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    print(f"===== {label} =====")
    reads = list(bam.fetch(CHROM, POS0, POS0 + 1))
    print(f"reads fetched: {len(reads)}")
    # base at position per read
    base_counter = collections.Counter()
    nm_dist = collections.Counter()
    second_mismatch = collections.Counter()
    tgt = POS0
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        qpos = None
        for p, q in r.get_aligned_pairs():
            if p == tgt:
                qpos = q
                break
        if qpos is None:
            base_counter["del/skip"] += 1
        else:
            base_counter[r.query_sequence[qpos]] += 1
        mm = md_mismatches2(r)
        nmd = r.get_tag("NM") if r.has_tag("NM") else None
        nm_dist[nmd] += 1
        if mm:
            mm_excl_tgt = [m for m in mm if m != tgt]
            for m in mm_excl_tgt:
                second_mismatch[m - POS0] += 1  # offset rel to variant
    print("base counts at site:", dict(base_counter))
    alt_bases = {b for b in base_counter if b not in ("C", "del/skip")}
    print("NM distribution:", dict(sorted(nm_dist.items(), key=lambda x: (x[0] is None, x[0]))))
    print("mismatch offsets rel variant (excluding the variant itself), top 15:",
          second_mismatch.most_common(15))
    # reads with NM>=1 that show NO alt mismatch (i.e., mismatch is elsewhere only)
    # check pair info & fragment
    starts = collections.Counter(r.query_name.split("/")[0] for r in reads)
    print("distinct qnames:", len(starts), "reads:", len(reads))
    # window pileup -50..+50
    wp = window_pileup(bam, label, POS0 - 50, POS0 + 50)
    nonref_positions = []
    for rp, (d, bc) in sorted(wp.items()):
        altsum = sum(v for b, v in bc.items() if b not in ("C",))  # ref base unknown per pos; handled below
        # we don't know reference base per position without fasta; instead report positions where a single non-most-common base >=20% and depth>=10
        if d >= 10:
            most = max(bc.values())
            others = d - most
            others_alt = {b: v for b, v in bc.items() if v == 0}
            if others / d > 0.1:
                nonref_positions.append((rp + 1 - POS0, d, {b: v for b, v in bc.items() if v > 0}))
    print(f"window -50..+50: positions with >10% non-majority bases (depth>=10): {len(nonref_positions)}")
    for x in nonref_positions[:20]:
        print("   ", x)
    bam.close()
print("DONE")