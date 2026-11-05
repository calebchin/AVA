import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access, pysam

POS = 105771431  # 0-based
REF, ALT = "T", "C"

def check(bam, tag):
    rows = []
    for col in bam.pileup("chr14", POS, POS + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            if b != ALT:
                continue
            bq = a.query_qualities[q] if a.query_qualities else None
            # full-read mismatch positions vs CIGAR (MD-free: use get_aligned_pairs + reference isn't available;
            # instead count matches using cigartuples ops I/S/D and report read geometry only)
            mism_pos = []
            qpos_of_alt = q
            for read in (a,):
                pass
            rows.append(dict(qname=a.query_name, pos_base=b, bq=bq, mapq=a.mapping_quality,
                             is_rev=a.is_reverse, start=a.reference_start, end=a.reference_end,
                             qlen=a.query_length, qpos_alt=q,
                             cig=[(op, l) for op, l in (a.cigartuples or [])][:8],
                             nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                             read_len_ref=a.reference_end - a.reference_start if a.reference_end else 0))
    print(f"== {tag}: {len(rows)} ALT reads")
    for r in rows:
        print("  ", r)

bt = bam_access.open_tumor()
check(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
check(bn, "NORMAL")
bn.close()