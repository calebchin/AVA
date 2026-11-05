"""Full introspection of one alt read and one ref read at VAR0273."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr22"; POS0 = 23237702

def main():
    bt = bam_access.open_tumor()
    cols = {}
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        alts = []; refs = []
        for pr in col.pileups:
            aln = pr.alignment; qpos = pr.query_position
            if qpos is None: continue
            b = aln.query_sequence[qpos].upper()
            if b == "A" and len(alts) < 2:
                alts.append((aln, qpos))
            elif b == "G" and len(refs) < 2:
                refs.append((aln, qpos))
        for tag, lst in (("ALT", alts), ("REF", refs)):
            for aln, qpos in lst:
                md = aln.get_tag("MD") if aln.has_tag("MD") else None
                print(f"--- {tag} read start={aln.reference_start} rev={aln.is_reverse} "
                      f"cigar={aln.cigarstring} MD={md} NM={aln.get_tag('NM') if aln.has_tag('NM') else None}")
                print("    stored seq (first 160):", aln.query_sequence[:160])
                print("    qpos at candidate:", qpos, "base:", aln.query_sequence[qpos],
                      "bq:", aln.query_qualities[qpos] if aln.query_qualities else None)
                for rp, qp in aln.get_aligned_pairs():
                    if POS0 - 12 <= rp <= POS0 + 2 and qp is not None:
                        print(f"    pair rp={rp} qp={qp} storedbase={aln.query_sequence[qp]}")
        break
    bt.close()

if __name__ == "__main__":
    main()