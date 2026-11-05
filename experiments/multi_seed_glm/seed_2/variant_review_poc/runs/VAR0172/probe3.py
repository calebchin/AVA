import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
CHROM, POS1, REF, ALT = "chr20", 54594713, "G", "A"

def span_consensus(bam, s, e):
    """majority base per ref position (0-based [s,e)) from primary, nondup reads."""
    cons = {}
    for col in bam.pileup(CHROM, s, e, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        votes = {}
        for pr in col.pileups:
            a, qpos = pr.alignment, pr.query_position
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or qpos is None: continue
            b = (a.query_sequence or "")[qpos].upper()
            votes[b] = votes.get(b, 0) + 1
        if votes:
            cons[p] = max(votes.items(), key=lambda kv: kv[1])  # (base, count)
    return cons

def read_mismatch_vs_cons(bam, read, cons):
    out = []
    for qpos, refpos in read.get_aligned_pairs(matches_only=True):
        if refpos is None or qpos is None: continue
        if refpos not in cons: continue
        rb = read.query_sequence[qpos].upper()
        cb, cn = cons[refpos]
        if rb != cb:
            out.append((refpos+1, cb, cn, rb, int(read.query_qualities[qpos]) if read.query_qualities else None))
    return out

for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    cons = span_consensus(bam, 54594660, 54594725)
    print(f"==== {tag}: consensus from {cons.get(54594712)} ")
    # find alt reads at locus
    for col in bam.pileup(CHROM, POS1-1, POS1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS1-1: continue
        for pr in col.pileups:
            a, qpos = pr.alignment, pr.query_position
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail or qpos is None: continue
            if (a.query_sequence or "")[qpos].upper() != ALT: continue
            mm = read_mismatch_vs_cons(bam, a, cons)
            print(f" alt read {a.query_name} span={a.reference_start+1}-{a.reference_end} rev={a.is_reverse} mism_vs_consensus:")
            for m in mm:
                print(f"    ref:{m[0]} cons={m[1]}(n={m[2]}) read={m[3]} bq={m[4]}")
            # read-pair check: mate span consensus check skipped; also report read-only strand
    # consensus base at the variant position itself for sanity (should be G)
    print("  consensusAtLocus:", cons.get(POS1-1))
    bam.close()
