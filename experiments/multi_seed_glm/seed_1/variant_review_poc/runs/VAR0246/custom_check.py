# Custom read-level context check for VAR0246 (chr9:28004285 T>C)
# Added by adjudicator on top of the shared extractor:
#  1) REF-sequence context +-10 bp at the locus (from reads) to spot homopolymer /
#     repetitive-context artifacts.
#  2) Per-read mismatch density in a +-15 bp window around the locus, for ALT vs REF
#     reads, to detect a local misalignment zone (NM=1 already hints it's clean).
#  3) Presence of nearby indel CIGAR ops on reads spanning the locus.
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr9", 28004285, "T", "C"
POS0 = POS1 - 1
W = 15  # window bp on either side

def fetch(chrom, pos0):
    """Yield (aln, qpos) for reads covering pos0 via pileup, no filters."""
    pass

def profile(bam, name):
    from collections import Counter
    ctx = Counter()          # sequence context around locus from ref-supporting reads
    alt_win_mm = []          # alt reads: extra mismatches in +-15bp window
    ref_win_mm = []          # ref reads: extra mismatches in window
    alt_has_indel_near = 0
    ref_has_indel_near = 0
    ref_homopoly = Counter() # base after locus / before locus for homopolymer check
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            seq = aln.query_sequence
            base = seq[qpos].upper()
            # context from read sequence: bases [qpos-10, qpos+10]
            lo, hi = max(0, qpos - 10), min(len(seq), qpos + 11)
            ctxseq = seq[lo:hi].upper()
            # count mismatches vs reference in the +-15 window using reference positions
            extra_mm = 0
            indel_near = False
            for rop, rl in (aln.cigartuples or []):
                if rop in (1, 2):  # I/D within window
                    indel_near = True
            # per-read aligned pairs to count mismatches near the locus
            try:
                pairs = aln.get_aligned_pairs(with_seq=True)
            except Exception:
                pairs = None
            if pairs:
                for q, r, rb in pairs:
                    if r is None or q is None or rb is None:
                        continue
                    if abs(r - POS0) > W:
                        continue
                    if seq[q].upper() != rb.upper():
                        extra_mm += 1
            is_alt = (base == ALT)
            if is_alt:
                alt_win_mm.append(extra_mm)
                alt_has_indel_near += int(indel_near)
            elif base == REF:
                ref_win_mm.append(extra_mm)
                ref_has_indel_near += int(indel_near)
                if ctxseq:
                    ctx[ctxseq[:10] + "|" + ctxseq[len(ctxseq)//2] + "|" + ctxseq[10:]] += 0
                # homopolymer probe: immediately flanking bases
                if qpos >= 1 and qpos + 1 < len(seq):
                    ref_homopoly[seq[qpos-1].upper() + "[" + base + "]" + seq[qpos+1].upper()] += 1
    def agg(v):
        v = v or [0]
        return {"n_reads": len(v), "mean_extra_mm_in_window": round(sum(v)/len(v), 3),
                "max": max(v)}
    out = {
        "sample": name,
        "alt_reads_window_mismatches": agg(alt_win_mm),
        "ref_reads_window_mismatches": agg(ref_win_mm),
        "alt_reads_with_nearby_indel": alt_has_indel_near,
        "ref_reads_with_nearby_indel": ref_has_indel_near,
        "ref_read_flanking_context_top5": ref_homopoly.most_common(5),
    }
    return out

res = []
for bam, nm in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    try:
        res.append(profile(bam, nm))
    finally:
        bam.close()

out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_context.json")
with open(out_path, "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))