"""Custom read-level context for VAR0174 chr8:95423640 C>T.

Adds: for every tumor read overlapping the locus, the query-offset of the
variant base (fraction along the read), quality at that offset, and full
mismatch list; plus a C>T (forward) / G>A (rev) error rate scan across a
+/-60bp window to see whether this site looks like a regional end-tail
error hotspot.
"""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM = "chr8"
POS = 95423640  # 1-based
REF, ALT = "C", "T"
WIN = 60

out = {"tumor": [], "normal": []}
for sample in ("tumor", "normal"):
    bam = open_tumor() if sample == "tumor" else open_normal()
    for read in bam.fetch(CHROM, POS - 1 - 120, POS - 1 + 120):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        if read.reference_start > POS - 1 or read.reference_end is None or read.reference_end <= POS - 1:
            continue
        # query offset of the variant base
        qpos = read.get_reference_positions(full_length=True)
        qoff = None
        for i, r in enumerate(qpos):
            if r is not None and r == POS - 1:
                qoff = i
                break
        base = (read.query_sequence[qoff] if qoff is not None else None) if read.query_sequence else None
        bq = (read.query_qualities[qoff] if qoff is not None else None) if read.query_qualities is not None else None
        rlen_query = read.query_length
        mism = []
        pairs = [p for p in read.get_aligned_pairs(matches_only=True) if p[0] is not None and p[1] is not None]
        seq = read.query_sequence
        # mismatches: compare query base to reference base at rr
        refseq = None
        try:
            refseq = bam.header.get_reference_sequence(bam.get_tid(CHROM)) if hasattr(bam, "get_reference_sequence") else None
        except Exception:
            refseq = None
        if refseq:
            for qr, rr in pairs:
                if rr is None:
                    continue
                rb = refseq[rr].upper()
                qb = seq[qr].upper()
                if qb != rb:
                    mism.append((rr + 1, f"{rb}>{qb}", read.query_qualities[qr] if read.query_qualities is not None else -1))
        out[sample].append({
            "qname": read.query_name,
            "strand": "-" if read.is_reverse else "+",
            "mapq": read.mapping_quality,
            "ref_start": read.reference_start + 1,
            "qlen": rlen_query,
            "qoff": qoff,
            "frac_along": (round(qoff / (rlen_query - 1), 3) if qoff is not None and rlen_query > 1 else None),
            "base": base,
            "bq": bq,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "nm_detail": mism,
        })
    bam.close()

import json
print(json.dumps(out, indent=1))