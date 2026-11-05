import sys
wd = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc"
sys.path.insert(0, wd + "/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr11", 127384987

def alt_read_mismatches(bam, label):
    print(f"== {label}")
    for r in bam.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        b = seq[r.reference_positions.get(POS - 1)] if POS - 1 in r.reference_positions else None
        if b and b.upper() == "T":
            quals = r.query_qualities
            nm = get_nm(r)
            print(f" read {r.query_name} strand={'-' if r.is_reverse else '+'} start={r.reference_start+1} mapq={r.mapping_quality} NM={nm}")
            pairs = [(qpos, rpos0, refb, seq[qpos], quals[qpos]) for qpos, rpos0, refb in r.get_aligned_pairs(with_seq=True) if qpos is not None]
            end0 = r.reference_end or 0
            mis = [(rpos0 + 1, refb.upper(), q.upper(), quals[qpos], rpos0 + 1 - r.reference_start if rpos0 < POS else rpos0 ) for qpos, rpos0, refb in r.get_aligned_pairs(with_seq=True) if qpos is not None and refb is not None and seq[qpos].upper() != refb.upper()]
            print("   len_aln=", len(pairs), " mismatches(pos, ref->base, qual):")
            for m in mis:
                print("     ", m[0], m[1] + ">" + m[2], "BQ", m[3])
    if b and b.upper() != "T":
        print("  (no alt-bearing read in slice... checking wider)")
    return

def get_nm(r):
    try:
        return r.get_tag("NM")
    except Exception:
        return None

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    bam = opener()
    alt_read_mismatches(bam, name)
    bam.close()