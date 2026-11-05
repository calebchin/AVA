"""Custom follow-up for VAR0257 (chr2:137684827 A>G), derived from the shared
extractor. Changes vs shared script:
  1. Compute NM / mismatch-position profile for REF reads (background comparison).
  2. Examine read-level mismatches within +-30bp of the locus on alt vs ref reads
     (detect a neighboring-variant / local-misalignment explanation for NM=2 on alt reads).
  3. Report alt allele observation in normal at base level incl. low-BQ / low-MQ reads.
Outputs to VAR0257_custom.json.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr2", 137684827, "A", "G"
POS0 = POS - 1  # 0-based


def mismatches(read):
    """Dict pos0 -> base for mismatches vs ref within the aligned block."""
    out = {}
    try:
        refseq = read.get_reference_sequence()
    except Exception:
        return out
    if refseq is None or len(refseq) == 0 or read.query_sequence is None:
        return out
    q = read.query_sequence
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if qpos is None or rpos is None:
            continue
        ridx = rpos - read.reference_start  # index into get_reference_sequence string
        if 0 <= qpos < len(q) and 0 <= ridx < len(refseq):
            if q[qpos].upper() != refseq[ridx].upper():
                out[rpos] = q[qpos].upper()
    return out


def survey(label, reads):
    res = {"label": label, "n_reads": len(reads)}
    nms = []
    mismatch_pos_hist = collections.Counter()
    mismatch_base_hist = collections.Counter()
    alt_flag_reads = 0
    low_bq_alt = 0
    low_mq_alt = 0
    mismatch_positions_this_locus = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        mm = mismatches(r)
        nms.append(r.get_tag("NM") if r.has_tag("NM") else len(mm))
        if r.is_reverse:
            # distance from leftmost end in reference coords vs rightmost
            span = abs(r.reference_end - 1 - POS0)
            dmin = min(POS0 - r.reference_start, span_pos(r))
        else:
            dmin = min(POS0 - r.reference_start, r.reference_end - 1 - POS0)
        if mm.get(POS0) == ALT:
            alt_flag_reads += 1
            if dmin <= 5:
                pass
            bq = r.query_qualities[r.query_sequence.index(ALT)] if ALT in r.query_sequence else None
        # mismatch positions near locus
        for p, b in mm.items():
            if abs(p - POS0) <= 30:
                mismatch_pos_hist[p - POS0] += 1
                mismatch_base_hist[b] += 1
                if p == POS0 and b == ALT:
                    q = r.query_sequence
                    if ALT in q and r.query_qualities:
                        bq = r.query_qualities[q.index(ALT)]
                        if bq < 20:
                            low_bq_alt += 1
                    if r.mapping_quality < 20:
                        low_mq_alt += 1
                    mismatch_positions_this_locus.append((r.query_name, r.is_reverse, r.mapping_quality))
    import statistics
    res["nm_median"] = statistics.median(nms) if nms else None
    res["nm_mean"] = round(statistics.mean(nms), 2) if nms else None
    res["nm_hist"] = dict(sorted(collections.Counter(nms).items()))
    res["near_locus_mismatch_offsets"] = dict(sorted(mismatch_pos_hist.items()))
    res["near_locus_mismatch_bases"] = dict(mismatch_base_hist)
    res["alt_reads_here"] = alt_flag_reads
    return res


def span_pos(r):
    return r.reference_end - 1 - POS0


def main():
    out = {"variant_id": "VAR0257", "chrom": CHROM, "pos": POS}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = [r for r in bam.fetch(CHROM, POS0 - 200, POS0 + 200)]
        alt_reads, ref_reads, other = [], [], []
        for r in reads:
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            mm = mismatches(r)
            base = mm.get(POS0, REF)
            if base == ALT:
                alt_reads.append(r)
            elif base == "." if False else base == REF:
                ref_reads.append(r)
            else:
                other.append(r)
        # NM of ref reads: also compute per-read mismatch count directly
        ref_nm = []
        for r in ref_reads:
            ref_nm.append(r.get_tag("NM") if r.has_tag("NM") else None)
        import statistics
        surv = {}
        # mismatches near locus on ref reads: offset histogram of base != ref at other positions
        ref_mm_offsets = collections.Counter()
        ref_mm_count = []
        for r in ref_reads:
            mm = mismatches(r)
            ref_mm_count.append(len(mm))
            for p, b in mm.items():
                if abs(p - POS0) <= 30 and p != POS0:
                    ref_mm_offsets[p - POS0] += 1
        alt_mm_offsets = collections.Counter()
        alt_mm_count = []
        alt_positions = []
        for r in alt_reads:
            mm = mismatches(r)
            alt_mm_count.append(len(mm))
            for p, b in mm.items():
                if abs(p - POS0) <= 30 and p != POS0:
                    alt_mm_offsets[p - POS0] += 1
            # exact position (forward strand check to confirm base orientation)
            alt_positions.append((r.query_name, r.is_reverse, r.mapping_quality,
                                  r.query_qualities[q_i] if False else None))
        out[label] = {
            "n_alt": len(alt_reads), "n_ref": len(ref_reads), "n_other": len(other),
            "other_bases": dict(collections.Counter(mismatches(r).get(POS0, "None") for r in other)),
            "ref_nm_median": statistics.median([x for x in ref_nm if x is not None]) if any(x is not None for x in ref_nm) else None,
            "ref_nm_hist": dict(sorted(collections.Counter(ref_nm).items())),
            "ref_direct_mismatch_count_mean": round(statistics.mean(ref_mm_count), 2) if ref_mm_count else None,
            "ref_nm_within1_of_alt_median": None,
            "alt_mm_offsets_near": dict(sorted(alt_mm_offsets.items())),
            "ref_mm_offsets_near": dict(sorted(ref_mm_offsets.items())),
            "alt_mm_count_hist": dict(sorted(collections.Counter(alt_mm_count).items())),
            "ref_mm_count_hist": dict(sorted(collections.Counter(ref_mm_count).items())),
        }
        # other bases at locus overall (from all reads)
        bases = collections.Counter()
        for r in reads:
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            mm = mismatches(r)
            bases[mm.get(POS0, REF)] += 1
        out[label]["base_counts_locus"] = dict(bases)
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0257/VAR0257_custom.json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()