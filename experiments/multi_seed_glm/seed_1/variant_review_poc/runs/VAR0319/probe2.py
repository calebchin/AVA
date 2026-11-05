"""Follow-up: mismatch-profile comparison. Do alt reads sit in a systematic
A-mismatch error mode that ref reads also show? And is C noise elevated at
neighboring ref-A positions (widespread A>C error context)?"""
import sys, re, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS = 150016450 - 1

bam = bam_access.open_tumor()
n_mis = Counter(); n_strand = Counter(); alt_extra = []
md_refbase = Counter()
for col in bam.pileup("chr7", POS, POS + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        base = a.query_sequence[qpos].upper()
        strand = "-" if a.is_reverse else "+"
        md = a.get_tag("MD") if a.has_tag("MD") else None
        if not md:
            continue
        # positions of mismatches within read (0-based query pos) and ref bases there
        qs = 0; misses = []
        for tok in re.findall(r"\d+|[ACGTNacgtn]", md):
            if tok.isdigit():
                qs += int(tok)
            else:
                refbase = tok.upper()
                misses.append((qs, refbase)); md_refbase[refbase] += 1; qs += 1
        key = (strand, base)
        n_strand[key] += 1
        n_mis[(strand, base, len(misses))] += 1
        if base == "C":
            alt_extra.append(dict(strand=strand, starts=misses, mapq=int(a.mapping_quality),
                                  name=a.query_name, md=md))
bam.close()

print("tumor reads at locus, per (strand, base):", dict(n_strand))
print("mismatch-count distribution (strand, base -> n_mismatches: count):")
for k in sorted(n_mis):
    print("  ", k, dict(n_mis[k]) if isinstance(n_mis[k], Counter) else n_mis[k])
print("MD-letter ref-base distribution over all mismatches in all reads:", dict(md_refbase))
print("\nalt(C) reads mismatch pattern:")
for r in alt_extra:
    print("  ", r["name"], "strand", r["strand"], "MQ", r["mapq"], "MD", r["md"], "mismatch qpos/refbase", r["starts"])

# normal alt read's mismatches are in main evidence; here check how many normal ref reads show any mismatch
bam = bam_access.open_normal()
nm_vals = []
for col in bam.pileup("chr7", POS, POS + 1, truncate=True, stepper="nofilter",
                      max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        if pr.query_position is None:
            continue
        nm_vals.append((a.query_sequence[pr.query_position].upper(),
                        a.get_tag("NM") if a.has_tag("NM") else None,
                        a.query_sequence[pr.query_position].upper() == "C"))
bam.close()
print("\nnormal reads (base, nm, isC):", nm_vals)