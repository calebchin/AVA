"""VAR0070 local probe: base composition at pos-2..pos+2 in tumor and normal.
Purpose: rule out coordinate/off-by-one issues when alt_count == 0 at the stated locus.
Imports bam_access from the shared read-only scripts dir; writes nothing outside VAR0070.
Run with -I style hygiene: only reads alignment files via bam_access.
"""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr12", 78194764
POS0 = POS1 - 1

def window_sample(bam, tag):
    bases = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, POS0 - 2, POS0 + 3, truncate=False, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p < POS0 - 2 or p > POS0 + 2:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                bases[p + 1]["del/skip"] += 1
                continue
            bases[p + 1][aln.query_sequence[qpos].upper()] += 1
    print(f"--- {tag} ---")
    for p in range(POS1 - 2, POS1 + 3):
        c = bases.get(p, {})
        tot = sum(c.values())
        s = " ".join(f"{b}:{n}" for b, n in sorted(c.items(), key=lambda kv: -kv[1]))
        marker = "  <== stated locus" if p == POS1 else ""
        print(f"  pos {p}: depth={tot}  {s}{marker}")

bt = bam_access.open_tumor()
window_sample(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
window_sample(bn, "NORMAL")
bn.close()