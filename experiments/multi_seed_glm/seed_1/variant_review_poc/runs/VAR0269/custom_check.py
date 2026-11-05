#!/usr/bin/env python
"""Custom supplementary checks for VAR0269 (chr14:96767888 C>G), run from my own folder.
Adds: read-length aware end-distance context, ref-read NM comparison, and
neighboring-mismatch context (other mismatched positions on alt reads) to see
whether alt reads carry a shared off-target mismatch cluster (FFPE/oxoG-style or
misalignment signature). Alignment access only via bam_access; no other files.
"""
import sys, os, statistics as st, json
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access

CHROM, POS1, REF, ALT = "chr14", 96767888, "C", "G"
POS0 = POS1 - 1
out = {}

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    read_lens, rlen_alt, rlen_ref = [], [], []
    nm_alt, nm_ref = [], []
    alt_end_dist = []
    # neighbor mismatch context: for alt reads, count mismatches vs ref base at
    # nearby positions within the same read (window +/-10bp), excluding our locus
    neighbor_mm = Counter()
    reads_carrying_variant = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                pass  # still record lengths/NM below but flag
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            is_alt = (base == ALT)
            rl = aln.infer_read_length() or (aln.query_length)
            read_lens.append(rl)
            (rlen_alt if is_alt else rlen_ref).append(rl)
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            if nm is not None:
                (nm_alt if is_alt else nm_ref).append(nm)
            if is_alt and qpos is not None:
                # distance to nearest end in READ coordinates (both ends)
                d1 = qpos + 1
                d2 = rl - qpos
                alt_end_dist.append(min(d1, d2))
                # scan whole read for other mismatched positions (reference-aware)
                refseq = bam.get_reference_sequence(CHROM) if hasattr(bam, "get_reference_sequence") else None
                if refseq is None:
                    try:
                        refseq = bam.get_reference_sequence()
                    except Exception:
                        refseq = None
                if refseq and aln.query_sequence:
                    qseq = aln.query_sequence
                    # map read -> ref via get_aligned_pairs (match/mismatch only)
                    for qp, rp in aln.get_aligned_pairs(matches_only=True):
                        if rp is None or qp is None:
                            continue
                        # exclude reads whose 5' start implies we are at our locus handled globally below
                        if rp == POS0:
                            continue
                        try:
                            rbase = refseq[rp].upper() if isinstance(refseq, str) else refseq.fetch(CHROM, rp, rp + 1).upper()
                        except Exception:
                            continue
                        if qseq[qp].upper() != rbase:
                            # classify: within +/-10 bp of our locus, or elsewhere
                            dist = rp - POS0
                            if -10 <= dist <= 10:
                                neighbor_mm["within10"] += 1
                            elif dist < 0:
                                neighbor_mm["upstream_far"] += 1
                            else:
                                neighbor_mm["downstream_far"] += 1
        break
    out[name] = dict(
        n_reads=len(read_lens),
        read_len=dict(min=min(read_lens) if read_lens else None,
                      median=st.median(read_lens) if read_lens else None,
                      max=max(read_lens) if read_lens else None),
        rlen_alt=dict(n=len(rlen_alt), min=min(rlen_alt) if rlen_alt else None,
                      median=st.median(rlen_alt) if rlen_alt else None),
        nm_ref=dict(n=len(nm_ref), mean=round(st.mean(nm_ref), 3) if nm_ref else None,
                    median=st.median(nm_ref) if nm_ref else None),
        nm_alt=dict(n=len(nm_alt), mean=round(st.mean(nm_alt), 3) if nm_alt else None,
                    median=st.median(nm_alt) if nm_alt else None),
        alt_end_dist_min_both_ends=dict(n=len(alt_end_dist), mean=round(st.mean(alt_end_dist), 3) if alt_end_dist else None,
                                        median=st.median(alt_end_dist) if alt_end_dist else None,
                                        min=min(alt_end_dist) if alt_end_dist else None,
                                        frac_within5=round(sum(1 for d in alt_end_dist if d <= 5) / len(alt_end_dist), 3) if alt_end_dist else None,
                                        frac_within10=round(sum(1 for d in alt_end_dist if d <= 10) / len(alt_end_dist), 3) if alt_end_dist else None,
                                        frac_within30=round(sum(1 for d in alt_end_dist if d <= 30) / len(alt_end_dist), 3) if alt_end_dist else None),
        ref_len_expected_near_end_frac_30=round(2 * 30 / (st.median(read_lens) if read_lens else 1), 3) if read_lens else None,
        neighbor_mm_window=neighbor_mm,
    )
    bam.close()

print(json.dumps(out, indent=2, default=dict))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_check.json"), "w") as f:
    json.dump(out, f, indent=2, default=dict)