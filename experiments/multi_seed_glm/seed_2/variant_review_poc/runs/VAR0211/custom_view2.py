# VAR0211 context check: ref sequence around locus + indel/CIGAR events near the site
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr3", 131680246, "A", "T"
POS0 = POS1 - 1
tu = bam_access.open_tumor()

# local reference context
seg = tu.fetch(CHROM, POS0-15, POS0+16)
seq = next(seg).query_sequence if False else None
# use ref sequence via fetch of reference: get from AlignmentFile.get_reference_sequence unavailable;
# derive consensus from reads instead: pileup window consensus
print("window 131680231-131680261 consensus-like pileup (tumor):")
for col in tu.pileup(CHROM, POS0-15, POS0+16, truncate=False, stepper="nofilter",
                     max_depth=100000, min_base_quality=0):
    from collections import Counter
    bases = Counter()
    indels = []
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary: continue
        q = pr.query_position
        if q is not None and aln.query_sequence:
            bases[aln.query_sequence[q].upper()] += 1
        # indels at this column (CIGAR ops after current position)
        for op, l in (aln.cigartuples or []):
            pass
        # indels anchored at this pos:
        indels.extend([(op, l) for op, l in (aln.cigartuples or []) if op in (1, 2)])
        # anchor by reference pos of indel
    # proper indel count anchored here
    ind_anchored = []
    for pr in col.pileups:
        aln = pr.alignment
        for op, l in (aln.cigartuples or []):
            if op in (1, 2):
                ind_anchored.append((op, l))
    print(col.reference_pos+1, dict(bases), "indel_ops_total_seen=", len(ind_anchored),
          "I=", sum(1 for o,l in ind_anchored if o==1), "D=", sum(1 for o,l in ind_anchored if o==2))
tu.close()
