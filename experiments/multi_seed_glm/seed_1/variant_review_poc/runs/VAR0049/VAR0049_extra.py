"""Supplementary read-level checks for VAR0049 (chr3:176852891 C>T).

Uses the shared bam_access helper. Computes:
  - reference sequence context +/-10bp around the locus (homopolymer / CpG check)
  - read-position histogram of the ALT base along the read
  - whether the two mates sharing a fragment start are the same fragment (mate coords)
  - per-read base identity at the locus for ALL primary reads (confirm ref/alt split)
"""
import sys
import collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr3", 176852891, "C", "T"
POS0 = POS1 - 1

bt = bam_access.open_tumor()
bn = bam_access.open_normal()


def context(bam):
    ref = bam.references and None
    # pull reference bases around the locus via a fetched read's CIGAR is unreliable;
    # use pysam's fetch with the reference via get_sequence if available
    try:
        seq = bam.reference_sequence  # not standard
    except AttributeError:
        seq = None
    return seq


def context_getref(bam):
    # bam_access exposes reference via contig fetch if a .fai is present; try
    for attr in ("get_reference_sequence", "fetch_reference_sequence"):
        if hasattr(bam, attr):
            try:
                return attr, getattr(bam, attr)(CHROM, POS0 - 10, POS1 + 10)
            except Exception:
                pass
    return None, None


for name, bam in (("tumor", bt), ("normal", bn)):
    print(f"== {name}: header ref-lookup ==")
    a, s = context_getref(bam)
    print(attr_name := a, (s[:10] + "..." if s is not None else "n/a"))


def read_stats(bam, label):
    base_counts = collections.Counter()
    alt_pos_hist = collections.Counter()
    alt_reads = []
    aln_by_qname_locus = {}
    for aln in bam.fetch(CHROM, POS0, POS1):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
            continue
        rp = aln.get_reference_positions()
        qpos = rp.index(POS0) if POS0 in rp else None
        if qpos is None:
            continue
        seq = aln.query_sequence
        qual = aln.query_qualities
        b = seq[qpos]
        base_counts[b] += 1
        if b == ALT:
            from_end = min(qpos, aln.infer_query_length() - 1 - qpos)
            alt_reads.append((aln.query_name, aln.reference_start, aln.next_reference_start,
                              aln.is_read1, aln.is_read2, qpos, from_end, int(qual[qpos]),
                              aln.mapping_quality, aln.get_tag("NM") if aln.has_tag("NM") else None))
            alt_pos_hist[qpos // 10 * 10] += 1
    aln = [x for x in base_counts.items()]
    print(f"== {label} primary non-dup reads spanning locus: {sum(base_counts.values())} ==")
    print("  base counts:", dict(base_counts))
    print(f"  {label} ALT read-position bins (query pos //10):", dict(sorted(alt_pos_hist.items())))
    # fragment check: group alt reads by (qname) -> mates of same fragment share qname
    names = collections.Counter(r[0] for r in alt_reads)
    dup_qnames = {n: c for n, c in names.items() if c > 1}
    print(f"  ALT reads: {len(alt_reads)}, distinct query names: {len(names)}, "
          f"qnames appearing >1x (same fragment, both mates alt): {dup_qnames}")
    # distinct fragment starts among alt reads
    starts = set(r[1] for r in alt_reads)
    print(f"  distinct reference_start among ALT reads: {len(starts)}")
    for r in alt_reads:
        print(f"    qname={r[0]} tstart={r[1]} next_ref_start={r[2]} "
              f"r1={r[3]} r2={r[4]} qpos={r[5]} dist_to_end={r[6]} bq={r[7]} mq={r[8]} nm={r[9]}")


read_stats(bt, "TUMOR")
read_stats(bn, "NORMAL")

# reference context from the alignment header-less route: use bam.pileup ref via
# the consensus is NOT the true reference; instead use pysam's faidx if available
try:
    import pysam
    ref = bt.get_reference_sequence if hasattr(bt, "get_reference_sequence") else None
    if ref is not None:
        c = bt.get_reference_sequence(CHROM, POS0 - 10, POS1 + 10)
        print("TUMOR ref context -10..+10:", c)
except Exception as e:
    print("ref context unavailable:", e)