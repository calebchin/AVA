"""Supplementary per-read view for VAR0135 chr20:47367694 A>C. Scratch script."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr20", 47367694 - 1  # 0-based
REF, ALT = "A", "C"
REF_FAKE = None  # reference sequence fetched from alignment header


def refseq(bam, start0, end0):
    # use pysam fasta reference via .references? Not available; use pileup mismatch base consensus instead.
    return None


def describe_read(r, pos0):
    # base at pos0
    qpos = None
    for q_start, q_end, ref_start in map(lambda x: (x[0], x[1], x[2]), r.get_aligned_pairs(matches_only=False)):
        pass
    pairs = r.get_aligned_pairs()
    for p in pairs:
        if p[1] == pos0 and p[0] is not None:
            qpos = p[0]
    base = r.query_sequence[qpos] if qpos is not None else None
    bq = r.query_qualities[qpos] if qpos is not None else None
    qpos_from_end = None
    if qpos is not None:
        qpos_from_end = min(qpos, len(r.query_sequence) - 1 - qpos)
    # mismatches vs ref: positions where read differs from ref base of CIGAR-matched blocks
    mm = []
    for p in pairs:
        ref_i, q_i = p[1], p[0]
        if ref_i is not None and q_i is not None:
            refb = r.get_reference_sequence()[ref_i].upper() if hasattr(r, "get_reference_sequence") else None
            rb = r.reference_sequence if False else None
            mm.append((ref_i, q_i))
    return dict(name=r.query_name, flag=r.flag, strand="-" if r.is_reverse else "+",
                mapq=r.mapping_quality, start=r.reference_start, cigar=r.cigarstring,
                base=base, bq=bq, qpos=qpos, qdist_end=qpos_from_end, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                nm_tag=r.get_tag("NM") if r.has_tag("NM") else None, mate=r.next_reference_start,
                dup=r.is_duplicate)


def main():
    for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
        sam = opener()
        print(f"===== {label} =====")
        reads = list(sam.fetch(CHROM, POS0, POS0 + 1))
        reads = [r for r in reads if not r.is_secondary and not r.is_supplementary]
        print(f"reads overlapping site (primary): {len(reads)}")
        alt_reads, ref_reads = [], []
        for r in reads:
            qpos = None
            for p in r.get_aligned_pairs():
                if p[1] == POS0 and p[0] is not None:
                    qpos = p[0]
            base = r.query_sequence[qpos] if qpos is not None else None
            bq = r.query_qualities[qpos] if qpos is not None else None
            if base == ALT:
                alt_reads.append((r, qpos, bq))
            elif base is not None:
                ref_reads.append((r, qpos, bq))
        print(f"ALT reads: {len(alt_reads)}")
        for r, qpos, bq in alt_reads:
            pairs = r.get_aligned_pairs()
            dist_end = min(qpos, len(r.query_sequence) - 1 - qpos)
            print(f"  ALT read {r.query_name}: strand={'-' if r.is_reverse else '+'} mapq={r.mapping_quality} bq={bq} "
                  f"cigar={r.cigarstring} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} "
                  f"start={r.reference_start} end_dist={dist_end} length={r.query_length} dup={r.is_duplicate} "
                  f"mate_pos={r.next_reference_start} mate_chrom={r.next_reference_id}")
            # where are the NM mismatches? list aligned positions whose read base differs from the reference
            mism = []
            for p in r.get_aligned_pairs():
                if p[1] is not None and p[0] is not None:
                    # get reference base from the read's reference via sam.get_reference_sequence
                    pass
            # pysam read has no ref seq; instead compare read base to REF at POS0 known; for others
            # use majority of ref reads at that reference position (local consensus)
            print(f"    sequence tail50: {r.query_sequence[-50:]}")
        # local per-position mismatch profile across +/- 30bp using majority ref of site reads
        # need reference sequence: use sam.fetch reference? Not accessible; approximate consensus from reads.
        print("  --- local consensus check (do OTHER reads disagree with reference near site?) ---")
        # consensus from ref_reads at POS0: all agree with REF by construction; skip.
        # Check mismatch positions of the alt read against the pileup consensus in +/-60bp
        lo, hi = POS0 - 60, POS0 + 60
        stack = {}
        for r2 in reads:
            for p in r2.get_aligned_pairs():
                ref_i, q_i = p[1], p[0]
                if ref_i is None or q_i is None or not (lo <= ref_i < hi):
                    continue
                stack.setdefault(ref_i, []).append((r2.query_name, r2.query_sequence[q_i], r2.query_qualities[q_i]))
        # majority base per position (no external ref available):
        import collections
        print("  positions where consensus != modal base in window +/-60 (candidate local polymorphisms/errors):")
        for ref_i in sorted(stack):
            bases = [b for _, b, _ in stack[ref_i]]
            c = collections.Counter(bases)
            top, n_top = c.most_common(1)[0]
            if len(c) > 1 and n_top < len(bases) * 0.95 and len(bases) > 5:
                alt_names = [(n, b) for n, b, _ in stack[ref_i] if b != top]
                print(f"    ref~{ref_i + 1}: modal={top} n_modal={n_top}/{len(bases)} other={collections.Counter(b for _, b in alt_names)} "
                      f"readnames={[n for n, _ in alt_names][:6]}")
        print("  alt-read mismatch vs modal base within +/-60:")
        for r, qpos, bq in alt_reads:
            bad = []
            for p in r.get_aligned_pairs():
                if p[1] is None or p[0] is None or not (lo <= p[1] < hi):
                    continue
                b = r.query_sequence[p[0]]
                modal = collections.Counter(x[1] for x in stack[p[1]]).most_common(1)[0][0]
                if b != modal:
                    bad.append((p[1] + 1, b, modal, r.query_qualities[p[0]]))
            print(f"    {r.query_name}: {len(bad)} diffs vs modal: {bad}")
        sam.close()
        print()


main()