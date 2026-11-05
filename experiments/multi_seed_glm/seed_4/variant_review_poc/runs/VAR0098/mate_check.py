import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 127619598 - 1
for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    print("#####", tag)
    ins = collections.defaultdict(list)
    for col in bam.pileup("chr3", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            if pr.query_position is None or a.query_sequence is None: continue
            base = a.query_sequence[pr.query_position].upper()
            isize = a.template_length
            mate_ref = a.next_reference_start if a.next_reference_start >= 0 else None
            mate_unm = a.mate_is_unmapped
            proper = a.is_proper_pair
            rname = a.next_reference_name if not mate_unm else "UNMAPPED"
            ins[base].append((a.query_name[:24], a.mapping_quality, isize, rname.replace("chr3", "chr3"), mate_ref, proper))
    for base, rows in ins.items():
        isize_vals = [abs(r[2]) for r in rows if r[2] is not None]
        isize_vals.sort()
        print(f"  base={base} n={len(rows)} isize med={isize_vals[len(isize_vals)//2] if isize_vals else None} "
              f"min={isize_vals[0] if isize_vals else None} max={isize_vals[-1] if isize_vals else None} "
              f"improper={sum(1 for r in rows if not r[5])} unmapped_mate={sum(1 for r in rows if r[4] is None)}")
        otherchrom = [r for r in rows if r[3] != "chr3"]
        if otherchrom: print("   mates on other chrom:", otherchrom)
    # print per-read for A reads
    for base, rows in ins.items():
        if base != "A": continue
        for r in rows:
            print("   ", r)
    bam.close()