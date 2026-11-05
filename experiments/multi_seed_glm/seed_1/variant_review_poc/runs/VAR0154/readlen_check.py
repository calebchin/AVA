import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
CHROM, POS0 = "chr7", 53260314 - 1
for tag, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    fwd_rev = collections.Counter(); lens = collections.Counter()
    nm_bin = collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate: continue
            if aln.query_sequence is None: continue
            qpos = pr.query_position
            if qpos is None: continue
            base = aln.query_sequence[qpos].upper()
            lens[aln.query_length or len(aln.query_sequence)] += 1
            if base == "C":
                fwd_rev["fwd" if not aln.is_reverse else "rev"] += 1
            try: nm_bin[f"base={base} nm>={int(aln.get_tag('NM'))>=3}"] += 1
            except KeyError: pass
    print(f"== {tag} ==")
    print("  read_lens:", dict(sorted(lens.items())))
    print("  fwd/rev (C-ref):", dict(fwd_rev))
    print("  nm>=3 by base:", dict(sorted(nm_bin.items())))
    bam.close()
