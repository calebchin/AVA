import sys, os, json, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam
CHROM, POS1, REF, ALT = "chr14", 28800268, "A", "T"
POS0 = POS1 - 1
out = {}

def sample_profile(bam):
    dset = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            dset.setdefault(base, []).append(aln)
    return dset

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    dset = sample_profile(bam)
    alt_reads = dset.get(ALT, [])
    ref_reads = dset.get(REF, [])
    info = {"alt_n": len(alt_reads), "ref_n": len(ref_reads)}
    # duplicate qnames (mate overlap double-count)
    qnames = [r.query_name for r in alt_reads]
    info["alt_distinct_qnames"] = len(set(qnames))
    # nearby indels within +/-15bp of the site among alt reads (CIGAR ops)
    def cigar_near_end(aln):
        # distance of variant from nearest CIGAR mismatch/indel on either side
        if aln.cigartuples is None: return None
        ops = aln.cigartuples
        rpos = aln.reference_start
        dists = []
        for op, l in ops:
            if op in (0, 1, 2, 3, 7, 8):  # M, I, D, N, =, X
                if op in (1, 2):  # insertion/deletion op boundaries
                    dists.append(abs(rpos - POS0))
                rpos += l if op not in (1, 4) else 0
        return dists
    indel_close = 0
    for r in alt_reads:
        for d in (cigar_near_end(r) or []):
            if d <= 15: indel_close += 1
    info["alt_reads_with_indel_within15bp"] = indel_close
    # per-read: number of aligned-pairs mismatches (X ops) within +/-20bp window
    near_mm_alt, near_mm_ref = [], []
    for label, reads, dest in (("alt", alt_reads, near_mm_alt), ("ref", ref_reads, near_mm_ref)):
        for r in reads:
            mm = 0
            try:
                for p, q, rb in r.get_aligned_pairs(with_seq=True):
                    if p is None or q is None: continue
                    if abs(p - POS0) <= 20 and rb is not None and rb.upper() in "ACGTN":
                        if r.query_sequence[q].upper() != rb.upper(): mm += 1
            except Exception:
                pass
            dest.append(mm)
    info["near_mismatch_alt_pct_gt0"] = (sum(1 for m in near_mm_alt if m > 0) / max(1, len(near_mm_alt)))
    info["near_mismatch_ref_pct_gt0"] = (sum(1 for m in near_mm_ref if m > 0) / max(1, len(near_mm_ref)))
    # relative position of variant in read (fraction 0-1)
    if alt_reads:
        fracs = []
        for r in alt_reads:
            # recompute qpos
            for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != POS0: continue
                for pr in col.pileups:
                    if pr.alignment is r and pr.query_position is not None:
                        L = r.infer_read_length() or 1
                        fracs.append(round(pr.query_position / max(1, L-1), 3))
        info["alt_rel_positions"] = sorted(fracs)
    out[name] = info
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0062/extra_features.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
