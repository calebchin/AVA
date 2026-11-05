import sys, os, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr6", 67381710  # 0-based
W = 15  # window +/-15bp

def window_pileup(bam, label):
    counts = {}  # pos -> Counter of bases (primary non-deletion)
    for col in bam.pileup(CHROM, POS - W, POS + W + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        c = Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                c["_del"] += 1
                continue
            c[aln.query_sequence[q].upper()] += 1
        counts[col.reference_pos] = c
    out = {}
    for p in sorted(counts):
        c = counts[p]
        tot = sum(v for k, v in c.items() if k != "_del")
        nonref = {k: v for k, v in c.items() if k not in ("A", "C", "G", "T", "_del") or (k != "_del" and v and k not in dominant(c))}
        out[p + 1] = dict(depth=tot, bases=dict(c))
    return out

def dominant(c):
    bases = {k: v for k, v in c.items() if k in "ACGT"}
    return set([max(bases, key=bases.get)]) if bases else set()

def report(bam, label):
    wp = window_pileup(bam, label)
    print(f"== {label} window chr6:{POS+1-W}-{POS+1+W} ==")
    for p, d in wp.items():
        b = {k: v for k, v in d["bases"].items() if v}
        mark = " <<<" if p == POS + 1 else ""
        print(f"  {p}: depth={d['depth']} {b}{mark}")

report(bam_access.open_tumor(), "TUMOR")
report(bam_access.open_normal(), "NORMAL")

# Alt-read sequence context: bases around variant in the 5 alt reads + fragment check
print("\n== TUMOR alt-read local context (pos +/- 10) ==")
for bam, label in [(bam_access.open_tumor(), "TUMOR"), (bam_access.open_normal(), "NORMAL")]:
    for col in bam.pileup(CHROM, POS, POS + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[q].upper()
            if base != "G" or label != "TUMOR":
                continue
            seq = aln.query_sequence
            lo, hi = max(0, q - 10), min(len(seq), q + 11)
            ctx = seq[lo:hi]
            marker = q - lo
            print(f"  {label} {aln.query_name} rev={aln.is_reverse} start={aln.reference_start+1} "
                  f"mate_refname={aln.next_reference_name} mate_pos={aln.next_reference_start+1} "
                  f"tid={aln.next_reference_id} "
                  f"ctx(-10..+10)={ctx[:marker]}[{base}]{ctx[marker+1:]}"
                  + (f" ctx={ctx[:marker]}[{base}]{ctx[marker+1:]}" if label == "NORMAL" else ""))
