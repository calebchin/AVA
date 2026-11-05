import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM = "chr15"
POS0 = 70449440 - 1
REF, ALT = "T", "G"

def examine(bam, name):
    print(f"=== {name} ===")
    for col in bam.pileup(CHROM, POS0 - 2, POS0 + 3, truncate=False, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            seq = aln.query_sequence or ""
            if qpos is not None:
                base = seq[qpos].upper() if qpos < len(seq) else None
                quals = aln.query_qualities
                bq = int(quals[qpos]) if quals is not None and qpos < len(quals) else None
                qlen = aln.query_length or len(seq)
                if qpos is not None:
                    end_dist = min(qpos, qlen - 1 - qpos)
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            mate_info = ""
            try:
                mate_info = f"isProper={aln.is_proper_pair}"
            except Exception:
                pass
            if base == ALT:
                # positions of mismatches vs ref within this read: get aligned pairs
                mism = []
                try:
                    for qr, ar, rb in aln.get_aligned_pairs(matches_only=True, with_seq=True):
                        if rb is None or ar is None: continue
                        r = rb.upper()
                        if ar is None or ar < len(seq): pass
                        else: continue
                        a = seq[ar].upper() if 0 <= ar < len(seq) else None
                        if a is None or a not in "ACGT":
                            continue
                        if rb is not None and r in "ACGT":
                            if a != r:
                                mism.append((r, a, ar - POS0))
                        else:
                            mism.append((r if r is not None else "?", a, ar - POS0))
                except Exception as e:
                    mism = f"err {e}"
                print(f"ALT {name}: base={base} bq={bq} end_dist={end_dist} nm={nm} strand={'-' if aln.is_reverse else '+'} "
                      f"start={aln.reference_start} mpq60 flag={aln.flag} mate={mate_info} mismatch_ctx(pos_rel_to_locus:ref>alt)={mism}")
    # NM distribution and ref reads mismatch context summary
    nms = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            seq = aln.query_sequence or ""
            qpos = pr.query_position
            base = seq[qpos].upper() if qpos is not None and qpos < len(seq) else None
            try: nm = int(aln.get_tag("NM"))
            except KeyError: nm = None
            key = (base, "rev" if aln.is_reverse else "fwd", nm)
            nms[key] = nms.get(key, 0) + 1
    print("NM histogram by (base,strand):", json.dumps({str(k): v for k, v in nms.items()}, sort_keys=True))

examine(bam_access.open_tumor(), "TUMOR")
examine(bam_access.open_normal(), "NORMAL")
