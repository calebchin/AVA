#!/usr/bin/env python
"""Supplementary context check for VAR0133 (custom, derived from bam_access).

1. Local reference/sequence context: +/-10bp around the locus (harm? motif? homopolymer?).
2. For each alt-supporting tumor read: list ALL mismatches across the whole read
   (not just NM) to check for co-misalignment / local damage clusters.
3. Alt reads' mate positions / insert sizes to check for a single odd fragment.
"""
import sys, json
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr4", 57138110, "G", "T"
p0 = POS - 1  # 0-based


def mismatches(read):
    """Return list of (ref_pos0, read_base, ref_base) mismatches, using cigar/MD-free path."""
    ref = read.get_reference_sequence()
    out = []
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        rb = ref[rpos - read.reference_start] if False else None
        out.append((rpos, read.query_sequence[qpos].upper()))
    # compute ref bases via bam reference is unavailable; use pileup-free comparison below
    return out


def main():
    report = {}

    # 1. context: fetch reference bases around locus via reads themselves (consensus of ref reads)
    # simpler: use the extractor's approach - gather bases of high-quality ref reads in window
    tumor = open_tumor()
    normal = open_normal()

    def pileup_window(file, start0, end0):
        cnt = {}
        for r in file.fetch(CHROM, start0, end0):
            if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            seq = r.query_sequence
            if seq is None:
                continue
            qual = r.query_qualities
            ref = r.get_reference_sequence()
            qi = 0
            ri = r.reference_start
            for ctype, clen in r.cigartuples or []:
                if ctype in (0, 7, 8):
                    for k in range(clen):
                        if start0 <= ri + k < end0:
                            q = seq[qi + k]
                            if qual is None or qual[qi + k] >= 30:
                                cnt.setdefault(ri + k, Counter())[("+" if not r.is_reverse else "-") + q]
                    qi += clen; ri += clen
                elif ctype in (2, 3):
                    ri += clen
                elif ctype in (1, 4):
                    qi += clen
                elif ctype == 5:
                    pass
        return cnt

    w = 12
    win = pileup_window(tumor, p0 - w, p0 + w + 1)
    ctx = {}
    for rp in range(p0 - w, p0 + w + 1):
        c = win.get(rp, Counter())
    report["local_consensus_ctx"] = " ".join(
        f"{'=' if rp != p0 else '>'}{POS + (rp - p0)}:{(win.get(rp, Counter()).most_common(1)[0][0][1] if win.get(rp) else 'N')}"
        for rp in range(p0 - w, p0 + w + 1)
    )

    # 2/3. per-alt-read full mismatch map + mate info
    alt_reads = []
    other_mismatch_rows = []
    # use the locus reference base via tumor ref-read consensus at POS itself
    at = pileup_window(tumor, p0, p0 + 1)
    ref_base = at.get(p0, Counter()).most_common(1)[0][0][1] if at.get(p0) else REF

    for r in tumor.fetch(CHROM, p0, p0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        q = r.query_sequence
        if q is None:
            continue
        base = None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == p0:
                base = q[qp].upper()
        if base is None or base != ALT:
            continue
        # all mismatches across this read
        refseq = r.get_reference_sequence()  # bam-backed reference sequence if available
        mm = []
        if refseq:
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                rb = refseq[rp - r.reference_start].upper() if refseq else None
                if rb and q[qp].upper() != rb:
                    mm.append(f"{CHROM}:{rp + 1}{rb}>{q[qp].upper()}")
        alt_reads.append(r.query_name)
        other_mismatch_rows.append({"read": r.query_name, "mismatches": mm,
                                    "mate_ref_start": r.next_reference_start,
                                    "insert": r.template_length,
                                    "mapq_mate": r.mapping_quality})

    report["ref_base_at_locus"] = ref_base
    report["n_alt_reads"] = len(other_mismatch_rows)
    report["alt_read_full_mismatches"] = other_mismatch_rows

    # normal reads: any ALT anywhere (loose, all mismatches at locus in normal)
    nalt = 0
    nat = 0
    for r in normal.fetch(CHROM, p0, p0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        q = r.query_sequence
        if q is None:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == p0:
                nat += 1
                if q[qp].upper() == ALT:
                    nalt += 1
    report["normal_alleles_counted"] = nat
    report["normal_alt_strict"] = nalt

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0133/context_check.json", "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps({k: v for k, v in report.items() if k != "alt_read_full_mismatches"}, indent=2))
    print("per-alt-read mismatch lists:")
    for row in other_mismatch_rows:
        print(" ", row["read"], row["mismatches"], "insert", row["insert"], "mate", row["mate_ref_start"])


if __name__ == "__main__":
    main()