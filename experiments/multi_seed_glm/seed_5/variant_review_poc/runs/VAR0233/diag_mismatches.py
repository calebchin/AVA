"""Diagnostic: authoritative mismatch offsets for alt reads via get_aligned_pairs(with_seq=True)."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0233")
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr6", 146009652, "A", "C"
ZPOS = POS - 1
WIN = 60

def main():
    f = open_tumor()
    alt_off = collections.Counter()
    ref_off = collections.Counter()
    n_alt = n_ref = 0
    detail = []
    for r in f.fetch(CHROM, ZPOS - WIN, ZPOS + WIN + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        aps = r.get_reference_positions()
        if len(aps) and not (aps[0] <= ZPOS <= aps[-1]):
            continue
        tag = None
        seq = r.query_sequence
        if seq[ZPOS - r.reference_start].upper() == ALT:
            n_alt += 1
            tag = r
        elif seq[ZPOS - r.reference_start].upper() == REF:
            n_ref += 1
        else:
            continue
        for q, p, rb in r.get_aligned_pairs(with_seq=True):
            if q is None or p is None or rb is None:
                continue
            b = seq[q].upper()
            rb = rb.upper()
            if b != rb:
                offset = p - ZPOS
                (alt_off if tag is r else ref_off)[offset] += 1
        if len(detail) < 3 and tag is r and n_alt <= 3:
            detail.append({"name": r.query_name, "nm": r.get_tag("NM"),
                           "mismatch_offsets": sorted({p - ZPOS for q, p, rb in r.get_aligned_pairs(with_seq=True)
                                                       if q is not None and p is not None and rb is not None
                                                       and seq[q].upper() != rb.upper()})})
        tag = None
    print("n_alt", n_alt, "n_ref", n_ref)
    altm = {k: v for k, v in sorted(alt_off.items())}
    refm = {k: v for k, v in sorted(ref_off.items())}
    print("ALT mismatch offsets:", json.dumps(altm))
    print("REF mismatch offsets:", json.dumps({k: v for k, v in refm.items() if abs(k) <= 40 if True}))
    print("sample detail:", json.dumps(detail))
    f.close()

main()