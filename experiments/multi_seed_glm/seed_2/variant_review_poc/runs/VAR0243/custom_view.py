#!/usr/bin/env python
"""Custom read-level views for VAR0243 chr20:40726689 C>T (derived from the shared
extractor; uses bam_access open_tumor/open_normal). Added views beyond the baseline
extractor:
  A) terminal-base analysis: how many reads at this site have the variant position as
     their FIRST or LAST aligned base, and the base composition at that terminal base
     among reads ending/starting exactly here (end-of-read error signature).
  B) fragment-level clustering: distinct mate-pair / fragment starts of alt reads,
     and whether any two alt reads are mates of the same pair (same QNAME).
  C) per-alt-read full detail: QNAME, cycle position (qpos vs qlen), BQ, NM tag,
     mismatch context (bases at read ends adjacent).
  D) window around the locus: count of C>T and T>C MISMATCHES in +/-2bp window to
     see whether neighboring positions show the same error pattern.
Writes nothing; prints to stdout.
"""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr20", 40726689, "C", "T"
POS0 = POS1 - 1


def all_reads_at_site(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            out.append(pr)
    return out


def detail(prs, tag):
    alt_rows, term = [], collections.Counter()
    read_end_here = collections.Counter()   # base carried by reads whose aligned span ENDS exactly at this ref pos
    read_start_here = collections.Counter()  # reads whose aligned span STARTS exactly here
    for pr in prs:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        qlen = aln.query_length or len(aln.query_sequence)
        is_last_base = (qpos == qlen - 1)
        is_first_base = (qpos == 0)
        ref_end = aln.reference_end  # 0-based exclusive
        ref_start = aln.reference_start
        if ref_end is not None and ref_end == POS0 + 1:
            read_end_here[base] += 1
        if ref_start == POS0:
            read_start_here[base] += 1
        if base == ALT:
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            alt_rows.append(dict(qname=aln.query_name, strand="-" if aln.is_reverse else "+",
                                 bq=bq, mapq=int(aln.mapping_quality), qpos=qpos, qlen=qlen,
                                 first=is_first_base, last=is_last_base,
                                 ref_start=ref_start, ref_end=ref_end, nm=nm,
                                 dup=aln.is_duplicate, sec=aln.is_secondary,
                                 supp=aln.is_supplementary))
    print(f"--- {tag}: alt-read full detail (n={len(alt_rows)}) ---")
    for r in alt_rows:
        print("   ", json.dumps(r))
    print(f"    reads whose aligned span ENDS exactly at this pos: {dict(read_end_here)}")
    print(f"    reads whose aligned span STARTS exactly at this pos: {dict(read_start_here)}")
    qnames = collections.Counter(r["qname"] for r in alt_rows)
    dup_names = {q: c for q, c in qnames.items() if c > 1}
    print(f"    alt reads sharing a QNAME (same pair): {dup_names if dup_names else 'none'}")
    starts = collections.Counter(r["ref_start"] for r in alt_rows)
    print(f"    distinct alt read left-starts: {len(starts)} -> {sorted(starts.items())}")
    ends = collections.Counter(r["ref_end"] for r in alt_rows)
    print(f"    distinct alt read right-ends: {len(ends)} -> {sorted(ends.items())}")
    return alt_rows


def window_mismatches(bam, tag, win=2):
    b = bam
    lo, hi = POS0 - win, POS0 + win
    counts = collections.Counter()
    depth = 0
    for col in b.pileup(CHROM, lo, hi, stepper="nofilter", max_depth=1_000_000,
                        min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (lo <= p <= hi):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None or aln.is_secondary or aln.is_supplementary:
                continue
            if p == POS0:
                continue
            # reference base at p: infer from pileup consensus as the most common base
            counts[(p, aln.query_sequence[qpos].upper())] += 1
    print(f"--- {tag}: raw base counts at neighboring positions (-2..+2, excl. site) ---")
    per_pos = collections.defaultdict(collections.Counter)
    for (p, base), c in counts.items():
        per_pos[p][base] += c
    for p in sorted(per_pos):
        print(f"    rel={p-POS0:+d} abs={p+1}: {dict(per_pos[p].most_common())}")


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    prs_t = all_reads_at_site(bt)
    prs_n = all_reads_at_site(bn)
    print(f"total pileup entries: tumor={len(prs_t)} normal={len(prs_n)}")
    t_alts = detail(prs_t, "TUMOR")
    n_alts = detail(prs_n, "NORMAL")
    window_mismatches(bt, "TUMOR")
    window_mismatches(bn, "NORMAL")
    bt.close(); bn.close()

    print("\n--- summary of key custom observations ---")
    t_last = sum(1 for r in t_alts if r["last"])
    t_first = sum(1 for r in t_alts if r["first"])
    n_last = sum(1 for r in n_alts if r["last"])
    both = set(r["qname"] for r in t_alts) & set(r["qname"] for r in n_alts)
    print(f"tumor alt reads at FIRST/LAST base of read: {t_first}/{t_last} of {len(t_alts)}")
    print(f"normal alt reads at last base: {n_last} of {len(n_alts)}")
    print(f"QNAMEs shared between tumor alt and normal alt reads: {both if both else 'none'}")


if __name__ == "__main__":
    main()