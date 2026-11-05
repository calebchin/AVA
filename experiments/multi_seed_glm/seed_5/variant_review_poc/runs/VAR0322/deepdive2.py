import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr7", 150918417
POS0 = POS1 - 1

# 1) reference sequence context +-25bp from a clean ref read (forward strand)
bt = bam_access.open_tumor()
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        if aln.query_sequence[qpos].upper() == "A" and not aln.is_reverse and qpos > 25 and (aln.query_length - qpos) > 25:
            ctx = aln.query_sequence[qpos-25:qpos+26]
            print("ref-read 51bp context around pos:", ctx)
            break
    break

# 2) alt reads: list actual mismatch positions vs reference
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        if aln.query_sequence[qpos].upper() == "T":
            mism = []
            for p, r in aln.get_aligned_pairs(matches_only=True):
                pass
            # walk aligned pairs and compare bases
            for p, q in aln.get_aligned_pairs(matches_only=True):
                if q is None or p is None:
                    continue
                qb = aln.query_sequence[q].upper()
                try:
                    rb = bt.get_reference_sequence()  # may not exist
                except Exception:
                    rb = None
            print("alt read", aln.query_name, "len", aln.query_length, "cigar", aln.cigarstring)
            seq = aln.query_sequence
            print("   seq:", seq[:90])
            break  # only first alt read in this pileup iteration
bt.close()