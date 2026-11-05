#!/usr/bin/env python
"""VAR0031: inspect the recurrent non-consensus miscalls at flanking positions
73231710 (T) and 73231747 (A) in tumor and normal: base quality, read number,
strand, MQ, softclip. If these also look 'high-quality R2', the chemistry makes
high-BQ positional errors in this window. Also compute a Fisher-style comparison:
tumor vs normal non-ref fraction at the locus and overall window."""
import sys
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

TARGETS = {73231710: "T", 73231747: "A"}


def inspect(bam, label):
    for tpos, tbase in TARGETS.items():
        p0 = tpos - 1
        nrows = 0
        for col in bam.pileup("chr2", p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0):
            if col.reference_pos != p0:
                continue
            rows = []
            nrows = len(col.pileups)
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[qp].upper()
                if b != tbase:
                    continue
                bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                rows.append(dict(base=b, bq=bq, mq=int(aln.mapping_quality),
                                 read=("R1" if aln.is_read1 else ("R2" if aln.is_read2 else "?")),
                                 rev=bool(aln.is_reverse),
                                 softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                                 start=int(aln.reference_start),
                                 qname=aln.query_name))
            print(f"{label} {tpos} {tbase}: {len(rows)}/{nrows} non-cons reads")
            for r in rows:
                print("   ", r)


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
print("=== TUMOR ===")
inspect(bt, "TUMOR ")
print("=== NORMAL ===")
inspect(bn, "NORMAL")
bt.close(); bn.close()

# Fisher-ish comparison tumor vs normal alt fraction at locus
from scipy.stats import fisher_exact
for table, tag in [([[3, 35], [1, 38]], "locus alt-vs-noalt tumor-vs-normal"),
                   ([[5, 33], [2, 37]], "any non-ref tumor vs normal")]:
    _, p = fisher_exact(table)
    print(f"{tag}: two-sided fisher p={p:.4f}  table={table}")