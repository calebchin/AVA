"""VAR0245 custom view: inspect the single alt read's full mismatch profile and
the local pileup context (neighboring mismatches nearby on the same fragment)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, POS0 = "chr5", 83995990, 83995989  # 0-based
import pysam

def base_at(read, pos0):
    ref_pos = pos0 - read.reference_start
    seq = read.query_sequence
    quals = read.query_qualities
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            return seq[qpos], quals[qpos]
    return None, None

def mismatches(read):
    """List (ref_pos0, ref_base, read_base, bq) mismatches vs reference."""
    ref = read.reference_name  # not useful; use pileupparent? Use get_aligned_pairs + reference not available directly.
    out = []
    # use read.get_aligned_pairs with matches_only and compare to reference via pysam FastaFile unavailable; instead use MD tag
    md = read.get_forward_sequence  # fallback
    return md  # placeholder

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    print(f"=== {name} ===")
    for col in bam.pileup(CHROM, POS0 - 2, POS0 + 3, truncate=True, stepper="nofilter", min_base_quality=0):
        refpos1 = col.reference_pos + 1
        counts = {}
        details = []
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip:
                counts["del/skip"] = counts.get("del/skip", 0) + 1
                continue
            b = pr.alignment.query_sequence[pr.query_position]
            q = pr.alignment.query_qualities[pr.query_position]
            counts[b] = counts.get(b, 0) + 1
            details.append((b, q, pr.alignment.mapping_quality, pr.alignment.is_read1, pr.alignment.query_name))
        print(f"pos {refpos1}: depth={col.n} counts={counts}")
        if 83995988 <= refpos1 <= 83995992:
            for b, q, mq, r1, qn in details:
                if b not in ("G",) or q < 20:
                    print(f"    unusual read: {qn} base={b} bq={q} mq={mq} read1={r1}")
    # dump MD/NM tags of any read carrying a non-ref base at POS
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        b, q = None, None
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                b = read.query_sequence[qp]
                q = read.query_qualities[qp]
        if b is not None and b != "G":
            tags = dict(read.get_tags())
            print(f"ALT-carrying read {read.query_name}: base={b} bq={q} NM={tags.get('NM')} MD={tags.get('MD')} start={read.reference_start+1} end={read.reference_end} mate_start={tags.get('MC','-')} flag={read.flag}")
    bam.close()