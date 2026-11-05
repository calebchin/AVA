"""Custom context check for VAR0244: mate-overlap double-counting and local
mismatch context on alt reads. Standalone read-level view only (bam_access)."""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr10", 37874352, "G", "C"
POS0 = POS1 - 1
FLANK = 20

def region_mismatch_profile(bam, sample):
    alt_reads, ref_reads, frag_keys = [], [], set()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            key = (a.query_name, a.is_read1)
            if base == ALT:
                alt_reads.append(a)
                frag_keys.add(key)
            elif base == REF:
                ref_reads.append(a)
    # fragment-level alt support: collapse mates of the same fragment
    frag_units = {}
    for a in alt_reads:
        qn = a.query_name
        frag_units.setdefault(qn, []).append(a)
    # per-alt-read: mismatches in +/-FLANK window (excluding the variant base itself),
    # mate overlap flag
    details = []
    other_mm = 0
    for a in alt_reads:
        qpos = None
        ref_pos = POS0
        # find query index for POS0
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos = qp
                break
        mm_in_window = 0
        if qpos is not None and a.query_sequence:
            start_q = max(0, qpos - FLANK)
            end_q = min(len(a.query_sequence), qpos + FLANK + 1)
            # walk aligned pairs, compare read base to reference base
            seq = a.query_sequence
            for qp, rp in a.get_aligned_pairs(matches_only=True):
                if qp is None or rp is None:
                    continue
                if start_q <= qp <= end_q and start_q <= qpos <= end_q:
                    pass
            # simpler: use get_aligned_pairs with pairs near window in ref coords
            for qp, rp in a.get_aligned_pairs(matches_only=True):
                if rp is None or qp is None:
                    continue
                if abs(rp - POS0) <= FLANK and qp != qpos:
                    if rp < len(a.query_sequence) or True:
                        try:
                            rb = bam.get_reference_sequence(CHROM, rp + 1, rp + 2).upper()
                        except Exception:
                            rb = None
                        if rb is None:
                            continue
                        qb = seq[qp].upper()
                        if qb != rb:
                            mm_in_window += 1
        mate_overlaps = False
        if a.is_proper_pair and a.next_reference_start >= 0:
            # does the mate alignment span the locus?
            if a.next_reference_start <= POS0 < (a.next_reference_start + a.infer_query_length() if False else POS0 + 1):
                pass
            # approximate: mate template start near
            if a.next_reference_start <= POS0 <= a.next_reference_start + (a.template_length if a.template_length else 0):
                mate_overlaps = True
        details.append(dict(name=a.query_name, read1=a.is_read1, mapq=int(a.mapping_quality),
                            mismatches_flank=mm_in_window, mate_might_overlap=mate_overlaps,
                            tlen=a.template_length))
        other_mm += mm_in_window
    n_unit = len(frag_units)
    multi = sum(1 for v in frag_units.values() if len(v) > 1)
    return dict(sample=sample, alt_reads=len(alt_reads), ref_reads=len(ref_reads),
                distinct_query_names=len(frag_units),
                fragments_with_both_mates_covering_site=multi,
                total_flank_mismatches_on_alt_reads_excl_site=other_mm,
                mean_flank_mismatches=round(other_mm / max(len(alt_reads), 1), 3),
                details=details)

out = {}
for bam, name in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    out[name] = region_mismatch_profile(bam, name)
    bam.close()
print(json.dumps(out, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0244/context_check.json", "w") as f:
    json.dump(out, f, indent=1)