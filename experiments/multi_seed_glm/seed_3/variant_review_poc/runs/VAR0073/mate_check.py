import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

VPOS0 = 70449439

def alt_reads(bam, name):
    out = []
    for col in bam.pileup("chr15", VPOS0, VPOS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0):
        for pr in col.pileups:
            aln = pr.alignment
            seq = aln.query_sequence or ""
            if pr.query_position is not None and pr.query_position < len(seq) and seq[pr.query_position].upper() == "G":
                out.append(aln)
    print(f"=== {name}: {len(out)} reads ===")
    for aln in out:
        print(f"ALT read: qname={aln.query_name} flag={aln.flag} start={aln.reference_start} "
              f"mate_start={aln.next_reference_start} tlen={aln.template_length} cigar={aln.cigarstring}")
        # fetch its mate by name/flag from the pileup at the locus: scan mate region
        mstart = aln.next_reference_start
        if mstart is None: continue
        mate_base = None; mate_cov = False
        lo, hi = VPOS0 - 1, VPOS0 + 2
        if mstart <= VPOS0 <= (mstart + aln.infer_read_length()):
            try:
                for a in bam.fetch("chr15", VPOS0, VPOS0 + 1):
                    if a.query_name == aln.query_name and a.is_reverse != aln.is_reverse:
                        mate_cov = True
                        try:
                            refp = a.get_reference_positions(full_length=False)
                            # find query position aligning to VPOS0
                            plist = a.get_aligned_pairs()
                            for q, r in plist:
                                if r == VPOS0:
                                    if q is not None:
                                        mate_base = a.query_sequence[q].upper()
                                        mq = a.query_qualities[q] if a.query_qualities else None
                                    break
                        except Exception as e:
                            mate_base = f"err {e}"
            except Exception as e:
                print("  fetch err", e)
        print(f"  mate covers locus: {mate_cov} mate_base_at_locus={mate_base}")

alt_reads(bam_access.open_tumor(), "TUMOR")
alt_reads(bam_access.open_normal(), "NORMAL")
