"""Custom follow-up for VAR0194: inspect the single ALT read's mismatch positions
and nearby-window alt bases in tumor, plus nearby 'T' mismatches on ref reads
(context artifact check). Read-only use of bam_access helper."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam  # noqa
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr6", 152157933, "G", "T"
zero = POS - 1


def mismatches(rec):
    out = []
    refpos, qpos = rec.reference_start, 0
    for op, ln in rec.cigartuples or []:
        if op in (0, 7, 8):  # M/=/X
            for i in range(ln):
                if rec.query_sequence[qpos + i] != "N":
                    out.append((refpos + i, rec.query_sequence[qpos + i], rec.query_qualities[qpos + i]))
            refpos += ln
            qpos += ln
        elif op in (1,):
            refpos += ln
            qpos += ln
        elif op in (2, 3):
            refpos += ln
        elif op in (4, 5):
            qpos += ln
    return out


def scan(bam, label):
    print(f"== {label} ==")
    for rec in bam.fetch(CHROM, POS - 60, POS + 60):
        if rec.is_secondary or rec.is_supplementary or rec.is_duplicate:
            continue
        seq = rec.query_sequence or ""
        base = rec.get_query_positions().get(zero) if hasattr(rec, "get_query_positions") else None
        if base is None:
            base = None
            rp, qp = rec.reference_start, 0
            for op, ln in rec.cigartuples or []:
                if op in (0, 7, 8):
                    if rp <= zero < rp + ln:
                        base = qp + (zero - rp)
                        break
                    rp += ln
                    qp += ln
                elif op in (1,):
                    qp += ln
                elif op in (2, 3):
                    if rp <= zero < rp + ln:
                        break
                    rp += ln
                elif op in (4, 5):
                    qp += ln
        if base is None:
            continue
        b = seq[base].upper() if base < len(seq) else "N"
        qual = rec.query_qualities[base] if base < len(rec.query_qualities) else -1
        mm = [(p - zero, al, q) for p, al, q in mismatches(rec)]
        tag = ""
        if b == ALT:
            tag = " <<< ALT READ"
            print(f"  ALT read name={rec.query_name} start={rec.reference_start} mapq={rec.mapping_quality} "
                  f"strand={'+' if rec.reference_start != rec.next_reference_start or True else '-'} "
                  f"bq={qual} enddist_l={base} enddist_r={len(seq)-1-base} mmpairs={mm}{tag}")
        elif b == REF:
            # count mismatching reads at site that carry other alt-like context
            pass
        else:
            print(f"  OTHER-base read b={b} bq={qual} mapq={rec.mapping_quality}")
    # count ref reads carrying a T mismatch within +-10bp (context artifact)
    n_ref_ctx = 0
    for rec in bam.fetch(CHROM, POS - 10, POS + 11):
        if rec.is_secondary or rec.is_supplementary:
            continue
        for p, al, q in mismatches(rec):
            if POS - 10 <= p + 1 <= POS + 10 and p != zero and al == ALT and q >= 20:
                n_ref_ctx += 1
                break
    print(f"  ref reads with a T-mismatch within +-10bp: {n_ref_ctx}")


scan(open_tumor(), "TUMOR")
scan(open_normal(), "NORMAL")