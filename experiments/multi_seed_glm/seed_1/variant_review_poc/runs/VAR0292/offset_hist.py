"""Scratch: aggregate mismatch-position histogram for all primary reads at VAR0292,
sep for ref(T)-reads and alt(C)-reads, to identify shared systematic mismatches."""
import sys, collections as cl
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0292")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
from VAR0292_extractor import read_mismatch_detail

CHROM, POS = "chr14", 105771432
POS0 = POS - 1

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    hist = {"alt": cl.Counter(), "ref": cl.Counter(), "alt_pairs": [], "alt_offsets_readlevel": []}
    print("===", tag)
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            if base not in ("T", "C"):
                continue
            _, offs = read_mismatch_detail(aln, POS0)
            grp = "alt" if base == "C" else "ref"
            hist[grp].update(offs)
            if base == "C":
                hist["alt_offsets_readlevel"].append(
                    (int(aln.reference_start) + 1, int(aln.mapping_quality),
                     "-" if aln.is_reverse else "+", offs))
    bam.close()
    print(" ref-read mismatch offset histogram:", dict(sorted(hist["ref"].items(), key=lambda kv: -kv[1])))
    print(" alt-read mismatch offset histogram:", dict(sorted(hist["alt"].items(), key=lambda kv: -kv[1])))
    print(" alt reads (rs, mapq, strand, offsets):")
    for r in hist["alt_offsets_readlevel"]:
        print("   ", r)