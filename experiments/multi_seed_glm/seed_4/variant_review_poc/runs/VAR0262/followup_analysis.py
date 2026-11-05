"""Follow-up for VAR0262: why do alt reads cluster? Are their extra mismatches end-biased?

For each window position use the majority base as consensus ref, then for each
alt read list its disagreeing positions (offset from its 5' end) and read
position. Also: reads at start 32742911 - which support T vs C.
"""
import collections
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr14", 32742922
WINDOW = 80


def main():
    f = open_tumor()
    pos0 = POS - 1

    # majority-consensus per window position
    cons = {}
    for col in f.pileup(CHROM, pos0 - WINDOW, pos0 + WINDOW + 1, truncate=False,
                        stepper="nofilter", min_base_quality=0):
        c = collections.Counter()
        for r in col.pileups:
            a = r.alignment
            if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            if r.is_del or r.is_refskip or r.query_position is None or a.query_sequence is None:
                continue
            bq = a.query_qualities[r.query_position] if a.query_qualities is not None else 0
            c[a.query_sequence[r.query_position] + ("" if bq >= 15 else "_LOW")] += 1
        best, n = None, 0
        for b, v in c.items():
            if b.endswith("_LOW"):
                continue
            if v > n:
                best, n = b, v
        cons[col.reference_pos] = best

    # reads carrying ALT: their mismatch offsets within read
    alt_reads = []
    all_reads = []
    for r in f.fetch(CHROM, pos0 - WINDOW, pos0 + WINDOW + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        full = r.get_reference_positions(full_length=True)
        base = None
        for i, p in enumerate(full):
            if p == pos0:
                base = r.query_sequence[i]
        if base is None:
            continue
        mm_offsets5 = []   # mismatches, offset from 5' end of read alignment
        mm_offsets3 = []
        for i, p in enumerate(full):
            if p is None or p not in cons:
                continue
            q = r.query_sequence[i]
            if q != cons[p] and not (p in (pos0 - 1, pos0, pos0 + 1)):
                mm_offsets5.append(i)
        aligned_len = len(full)
        rec = dict(qname=r.qname, start=r.reference_start + 1,
                   strand="-" if r.is_reverse else "+", base=base, aln_len=aligned_len,
                   nm=r.get_tag("NM") if r.has_tag("NM") else None,
                   reads5=mm_offsets5)
        all_reads.append(rec)
        if base == "T":
            alt_reads.append(rec)

    print("ALT reads: mismatches (offset from 5' aligned end, aligned_len):")
    for r in sorted(alt_reads, key=lambda x: x["start"]):
        print(f"  start {r['start']} {r['strand']} len {r['aln_len']} NM {r['nm']} "
              f"mm@5'offsets {r['reads5']} aln_len={r['aln_len']}")
    print()

    # reads starting at 32742911: base at site
    starts = collections.Counter()
    for r in all_reads:
        if r["start"] in (32742911, 32742912, 32742914, 32742916):
            starts[(r["start"], r["base"], r["strand"])] += 1
    print("reads with specific starts:", dict(starts))

    # For reference: what do alt-read mismatches look like vs ref reads?
    ref_mms = [r["reads5"] for r in all_reads if r["base"] == "C"]
    n_ref_mm_reads = sum(1 for m in ref_mms if m)
    print(f"\nref reads with any consensus mismatch inside window-read: {n_ref_mm_reads}/{len(ref_mms)}")

    # 5'-end vs rest distribution of alt mismatches
    off = collections.Counter()
    for r in alt_reads:
        for o in r["reads5"]:
            off[o] += 1
    print("alt-read mismatch offsets from 5' aligned end:", dict(sorted(off.items())))
    # normalize: how many alt reads had >2 mismatches
    f.close()


main()