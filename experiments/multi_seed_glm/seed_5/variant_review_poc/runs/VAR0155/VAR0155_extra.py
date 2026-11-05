"""Extra read-level features for VAR0155 chr5:30647180 C>A.
Custom additions on top of the shared extractor:
  - ref-read NM distribution (baseline mismatch burden) for tumor & normal
  - per-read mismatch positions within +/-10bp of the locus for ALL reads
    (are Alt reads mismatched at neighbors too -> misalignment/low-complexity context?)
  - sequence context around the locus (simple repeats nearby?)
  - alt counts among forward-strand reads specifically, and alt count by read1/read2
  - overlap: fraction of reads spanning the site in each direction (strand representation)
"""
import sys
import statistics
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0, REF, ALT = "chr5", 30647180 - 1, "C", "A"
FLANK = 10


def analyze(path_open, name):
    f = path_open
    ref_reads = 0
    alt_reads = 0
    other = 0
    ref_nm = []
    ref_fwd_nm = []
    ref_rev_nm = []
    ref_bq_fwd = []
    ref_bq_rev = []
    alt_rows = []
    nm_by_base = {}
    for read in f.fetch(CHROM, POS0 - 200, POS0 + 200):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        if read.mapping_quality < 1:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        pos = read.get_reference_positions()
        if POS0 not in pos:
            continue
        idx = pos.index(POS0)
        base = seq[idx]
        bq = int(qual[idx])
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        # local mismatches: compare read bases to ref over window
        if nm is not None:
            nm_by_base.setdefault(base, []).append(nm)
        row = {
            "base": base, "bq": bq, "nm": nm, "strand": "-" if read.is_reverse else "+",
            "mq": read.mapping_quality, "is_paired": read.is_paired,
            "read1": read.is_read1, "read2": read.is_read2,
            "start": read.reference_start, "index_in_read": idx,
            "read_len": read.query_length,
        }
        if base == REF:
            ref_reads += 1
            if nm is not None:
                ref_nm.append(nm)
                (ref_fwd_nm if not read.is_reverse else ref_rev_nm).append(nm)
            (ref_bq_fwd if not read.is_reverse else ref_bq_rev).append(bq)
        elif base == ALT:
            alt_reads += 1
            # neighbors within window as (refpos, read_base, ref_base, bq)
            neigh = []
            refseq = f.get_reference_sequence() if hasattr(f, "get_reference_sequence") else None
            for d in range(-FLANK, FLANK + 1):
                p2 = POS0 + d
                if p2 in pos:
                    rb = seq[pos.index(p2)]
                    bb = int(qual[pos.index(p2)])
                    neigh.append((p2 + 1, rb, bb))
            row["neighbors"] = neigh
            alt_rows.append(row)
        else:
            other += 1
    print(f"== {name} ==")
    print(f"ref={ref_reads} alt={alt_reads} other={other}")
    if ref_nm:
        print(f"ref NM: mean={statistics.mean(ref_nm):.2f} median={statistics.median(ref_nm)} "
              f"dist={dict(sorted(Counter(ref_nm).items()))}")
        if ref_fwd_nm:
            print(f"  ref fwd NM: med={statistics.median(ref_fwd_nm)} mean={statistics.mean(ref_fwd_nm):.2f} "
                  f"dist={dict(sorted(Counter(ref_fwd_nm).items()))}")
        if ref_rev_nm:
            print(f"  ref rev NM: med={statistics.median(ref_rev_nm)} mean={statistics.mean(ref_rev_nm):.2f} "
                  f"dist={dict(sorted(Counter(ref_rev_nm).items()))}")
    if ref_bq_fwd:
        print(f"  ref fwd BQ med={statistics.median(ref_bq_fwd)} min={min(ref_bq_fwd)}")
    if ref_bq_rev:
        print(f"  ref rev BQ med={statistics.median(ref_bq_rev)} min={min(ref_bq_rev)}")
    for r in alt_rows:
        neigh_nonref = [(p, b, q) for (p, b, q) in r["neighbors"] if b != REF and q > 0]
        # neighbor info limited: show base and qual at +/- up to 10
        print(f"ALT {r['strand']} bq={r['bq']} mq={r['mq']} nm={r['nm']} readlen={r['read_len']} "
              f"idx={r['index_in_read']} start={r['start']} pos_from_5p={r['index_in_read']} "
              f"pos_from_3p={r['read_len'] - r['index_in_read'] - 1 if r['strand'] == '+' else r['index_in_read']} "
              f"read1={r['read1']} read2={r['read2']}")
        print(f"    neighbors(+-10): {r['neighbors']}")
    f.close()


with open_tumor() as tf:
    analyze(tf, "TUMOR")
with open_normal() as nf:
    analyze(nf, "NORMAL")