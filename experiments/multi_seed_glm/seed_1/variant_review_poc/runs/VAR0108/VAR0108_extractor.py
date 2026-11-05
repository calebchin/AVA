"""Custom follow-up view for VAR0108 (chr2:99761202 A>T).

Derived from the shared extractor's approach but computing per-read mismatch
positions (with base qualities) and neighborhood context that the shared tool
does not report. Read-only use of the shared bam_access helper.
"""
import sys
from collections import defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 99761202, "A", "T"
pos0 = POS - 1


def read_detail(handle, label):
    print(f"=== {label} : reads overlapping {CHROM}:{POS} ===")
    for read in handle.fetch(CHROM, pos0, pos0 + 1):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        qpos = None
        for q, r in read.get_aligned_pairs(matches_only=False):
            if r == pos0:
                qpos = q
                break
        base_at = read.query_sequence[qpos].lower() if qpos is not None else "-"
        bq_at = read.query_qualities[qpos] if qpos is not None else -1
        mm_list = []
        for q, r, ref_b in read.get_aligned_pairs(matches_only=True, with_seq=True):
            if r is None or q is None:
                continue
            if read.query_sequence[q].upper() != ref_b.upper():
                mm_list.append((r + 1, ref_b.upper(), read.query_sequence[q].upper(),
                                read.query_qualities[q]))
        left = min(POS - 1 - read.reference_start, 99)
        right = min(read.reference_end - POS, 99)
        print(f"{read.query_name[:28]:28s} start={read.reference_start} alen={read.query_alignment_length} "
              f"base@pos={base_at} bq={bq_at} "
              f"MQ={read.mapping_quality} strand={'+' if not read.is_reverse else '-'} "
              f"end(left/right)={left}/{right} MM={mm_list}")


def context(handle, label, span=15):
    print(f"=== {label} : per-position mismatch alleles {POS - span}..{POS + span} ===")
    counts = {POS + d: defaultdict(int) for d in range(-span, span + 1)}
    for read in handle.fetch(CHROM, pos0 - span, pos0 + span + 1):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        for q, r, ref_b in read.get_aligned_pairs(matches_only=True, with_seq=True):
            if r is None or q is None:
                continue
            if POS - span <= r + 1 <= POS + span and read.query_sequence[q].upper() != ref_b.upper():
                counts[r + 1][read.query_sequence[q].upper()] += 1
    for p in sorted(counts):
        if counts[p]:
            print(f"  pos {p}: " + ", ".join(f"{b}={c}" for b, c in sorted(counts[p].items())))


t = open_tumor()
n = open_normal()
read_detail(t, "TUMOR")
read_detail(n, "NORMAL")
context(t, "TUMOR")
context(n, "NORMAL")