import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import statistics

CHROM, POS, REF, ALT = "chr10", 39329718, "A", "T"

def read_mm_positions(read):
    """Return set of reference positions where read base != ref-like mismatch (excl indels)."""
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        return None
    ref_pos = read.reference_start
    mism = []
    # iterate cigar
    seq = read.query_sequence
    qual = read.query_qualities
    ref_pos = read.reference_start
    for op, ln in read.cigartuples or []:
        if op == 0:
            for i in range(ln):
                mism.append((ref_pos + i, seq[i]))
            ref_pos += ln
        elif op in (1,):
            pass
        elif op in (2, 3):
            ref_pos += ln
        elif op == 4 or op == 5:
            pass
    return mism

def summarize(handle, sample):
    ref_nm, alt_nm = [], []
    ref_bq, alt_bq = [], []
    alt_mm_near = 0
    ref_mm_near = 0
    locus = POS - 1
    for read in handle.fetch(CHROM, POS - 1, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        base = read.query_sequence[read.query_alignment_start:]  # naive; better: aligned base
        # get base at locus via aligned pairs
        b = None; bq_v = None
        for qp, rp in read.get_aligned_pairs(matches_only=False):
            if rp == locus and qp is not None:
                b = read.query_sequence[qp]
                bq_v = read.query_qualities[qp]
                break
        if b is None:
            continue
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        mism_positions = read_mm_positions(read)
        # mismatches within 30bp of locus (excluding locus itself)
        near = sum(1 for rp, base_ in (mism_positions or []) if abs(rp - locus) <= 30 and rp != locus and base_ != "A")
        is_alt = (b == ALT)
        is_ref = (b == REF)
        target_ref = alt_nm if is_alt else ref_nm
        target_bq = alt_bq if is_alt else ref_bq
        if (is_alt or is_ref) and nm is not None:
            target_ref.append(nm)
            target_bq.append(bq_v)
        if is_alt:
            alt_mm_near += near
        elif is_ref:
            ref_mm_near += near
    print(f"== {sample} ==")
    for name in ("ref", "alt"):
        nms = ref_nm if name == "ref" else alt_nm
        bqs = ref_bq if name == "ref" else alt_bq
        if nms:
            print(f"  {name}: n={len(nms)} NM med={statistics.median(nms)} mean={sum(nms)/len(nms):.2f} "
                  f"max={max(nms)} nm0={nms.count(0)} nm_gt3={sum(1 for x in nms if x > 3)}")
        if bqs:
            print(f"  {name}: N within 30bp of locus, mean mismatch-excluding-locus count = "
                  f"{'ALTM' if name=='alt' else 'REFM'}_mean")
    print(f"  alt reads mean near-mismatch count (30bp, excl locus): {alt_mm_near / max(1, len(alt_nm)):.2f}")
    print(f"  ref reads mean near-mismatch count (30bp, excl locus): {ref_mm_near / max(1, len(ref_nm)):.2f}")

for h, s in ((open_tumor(), "TUMOR"), (open_normal(), "NORMAL")):
    summarize(h, s)
    h.close()