"""Extra read-level views for VAR0201 chr7:150163311 C>T."""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 150163311, "C", "T"
REG = f"{CHROM}:{POS-121}-{POS+120}"  # 1-based region

def reads_near(handle, pos, window=121):
    return list(handle.fetch(CHROM, pos - window, pos + window))

def summarize(sample, reads, pos=POS):
    print(f"===== {sample}: reads overlapping region {len(reads)}")
    alt_rows, ref_rows = [], []
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if not (r.reference_start <= pos - 1 < r.reference_end):
            continue
        # find query position of the variant base
        qp = r.get_reference_positions(full_length=True)
        idx = pos - 1 - r.reference_start
        if idx >= len(qp) or qp[idx] is None:
            continue  # insertion/del at site
        base = r.query_sequence[idx]
        bq = r.query_qualities[idx]
        # count mismatches vs reference from pair tag
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # mismatch positions (needs MD)
        md = r.get_tag("MD") if r.has_tag("MD") else None
        row = dict(strand="-" if r.is_reverse else "+",
                   mapq=r.mapping_quality, base=base, bq=int(bq),
                   end_dist_l=idx, end_dist_r=len(r.query_sequence) - 1 - idx,
                   nm=nm, read1=r.is_read1, start=r.reference_start,
                   clip=r.cigartuples and (r.cigartuples[0][1] if r.cigartuples[0][0] == 4 else 0),
                   md=md)
        (alt_rows if base == ALT else ref_rows if base == REF else []).append(row)
    return alt_rows, ref_rows

t = open_tumor()
tr = reads_near(t, POS)
ta, tf = summarize("TUMOR", tr)
print(f"TUMOR alt rows ({len(ta)}):")
for r in ta: print(r)
n_alt = len(ta)
print(f"TUMOR ref rows: {len(tf)}; NM distribution of ref reads:")
from collections import Counter
print(Counter(r['nm'] for r in tf))
print("ref strand:", Counter(r['strand'] for r in tf))
print("ref read1/read2 among alt-strand population check skipped")

# alt-read MD tails: check other mismatches
print("\nTUMOR alt reads MD tags:")
for r in ta:
    print(" ", r['start'], r['strand'], "mapq", r['mapq'], "MD", r['md'], "read1", r['read1'], "clips", r['clip'])

n = open_normal()
nr = reads_near(n, POS)
na, nf = summarize("NORMAL", nr)
print(f"\nNORMAL alt rows ({len(na)}):")
for r in na: print(r)
print("NORMAL ref NM:", Counter(r['nm'] for r in nf))

# forward-rev strand of full pair: check mates of alt reads
print("\nTUMOR: mates of alt reads:")
for r in tr:
    if not (r.reference_start <= POS - 1 < r.reference_end) or r.is_duplicate:
        continue
    if not r.is_unmapped and r.reference_start <= POS-1 < r.reference_end:
        qp = r.get_reference_positions(full_length=True)
        idx = POS - 1 - r.reference_start
        if idx < len(qp) and qp[idx] is not None and r.query_sequence[idx] == ALT:
            print("  alt-read", r.query_name, "mate_start", r.next_reference_start, "mate_refname", r.next_reference_id)