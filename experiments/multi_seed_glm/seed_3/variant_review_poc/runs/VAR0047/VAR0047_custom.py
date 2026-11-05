"""Custom extra features for VAR0047: ref-read NM background, base qualities at
the locus for all reads, strand composition, and neighboring mismatch context."""
import statistics
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 70554019, "A", "T"
idx = POS - 1  # 0-based

def report(sample, fh):
    ref_nm, alt_nm = [], []
    bq_ref, bq_alt = [], []
    fwd = rev = 0
    read_pos_alt = []
    for r in fh.fetch(CHROM, idx, POS):
        if r.mapping_quality < 1 or r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        qual = r.query_qualities
        # find read offset of the locus
        rp = r.get_reference_positions()
        off = rp.index(idx) if idx in rp else None
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if off is None:
            continue
        base = seq[off].upper()
        bq = qual[off] if qual is not None else None
        if r.is_reverse:
            rev += 1
        else:
            fwd += 1
        if base == ALT:
            alt_nm.append(nm); bq_alt.append(bq); read_pos_alt.append((off, seq.lower().count("t")))
        elif base == REF:
            ref_nm.append(nm); bq_ref.append(bq)
    print(f"== {sample} ==")
    print(f"  strand all primary aligned reads: fwd={fwd} rev={rev}")
    print(f"  REF: n={len(ref_nm)} NM median={statistics.median(ref_nm) if ref_nm else None} mean={round(statistics.mean(ref_nm),2) if ref_nm else None} max={max(ref_nm) if ref_nm else None}")
    print(f"       NM dist: {sorted(ref_nm)}")
    print(f"       BQ median={statistics.median(bq_ref) if bq_ref else None}")
    print(f"  ALT: n={len(alt_nm)} NM={sorted(alt_nm)} BQ={bq_alt}")
    print(f"  alt-read offsets-in-read (distance from left end): {read_pos_alt}")

with open_tumor() as tf:
    report("tumor", tf)
with open_normal() as nf:
    report("normal", nf)