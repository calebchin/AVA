import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam, bam_access, statistics as st

chrom, pos0, ref, alt = "chr13", 21192500, "A", "G"
W = 15  # context window for neighbor mismatches

for name, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    reads = [r for r in bam.fetch(chrom, pos0-1, pos0) if not r.is_unmapped and not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
    refreads, altreads, other = [], [], []
    for r in reads:
        seq = r.query_sequence
        if seq is None or r.reference_start is None: continue
        off = pos0 - r.reference_start
        if off < 0 or off >= len(seq): continue
        b = seq[off].upper()
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rec = dict(start=r.reference_start, nm=nm, mapq=r.mapping_quality,
                   bq=None, off=off, end_dist=min(off, len(seq)-1-off), readlen=len(seq),
                   pair_start=r.next_reference_start, mate_same_site=(r.next_reference_start is not None and r.next_reference_start-1 <= pos0 < r.next_reference_start-1+200))
        # base quality
        q = r.query_qualities
        if q is not None: rec["bq"] = int(q[off])
        # neighbor mismatches within window
        mm = 0
        rp = r.get_aligned_pairs(matches_only=True)
        for qpos, rpos in rp:
            if abs(rpos - pos0) <= W and qpos is not None and seq[qpos].upper() != r.get_reference_sequence()[rpos - r.reference_start].upper() if False else False:
                pass
        rec["neighbor_mm"] = mm
        if b == ref: refreads.append(rec)
        elif b == alt: altreads.append(rec)
        else: other.append(rec)
    print(f"== {name}: n={len(reads)} ref={len(refreads)} alt={len(altreads)} other={len(other)}")
    if refreads:
        nms = [r["nm"] for r in refreads if r["nm"] is not None]
        print("  ref NM: mean=%.2f median=%s max=%s n>2=%d/%d" % (st.mean(nms), st.median(nms), max(nms), sum(1 for x in nms if x and x>2), len(nms)))
        print("  ref end_dist: min=%d median=%d" % (min(r["end_dist"] for r in refreads), st.median([r["end_dist"] for r in refreads])))
    for r in altreads:
        print("  ALT read:", r)
    for r in other:
        print("  OTHER read:", r)
    # detailed neighbor mismatch for alt + a sample of ref reads
    def neighbor_detail(r, is_alt):
        seq = r.query_sequence; q = r.query_qualities
        pairs = r.get_aligned_pairs(matches_only=True)
        out = []
        for qpos, rpos in pairs:
            if abs(rpos - pos0) <= 6:
                refb = r.get_reference_sequence()[rpos - r.reference_start].upper()
                qb = seq[qpos].upper()
                if qb != refb:
                    out.append((rpos - pos0, qb, refb, int(q[qpos])))
        return out
    import pysam as P
    got = set()
    for r in reads:
        if r.reference_start is None or r.query_sequence is None: continue
        off = pos0 - r.reference_start
        if off < 0 or off >= len(r.query_sequence): continue
        got.add(r.query_sequence[off].upper())
        if r.query_sequence[off].upper() != "A":
            print("  non-ref-read detail: start=%d base=%s mapq=%d nm=%s" % (r.reference_start, r.query_sequence[off].upper(), r.mapping_quality, r.get_tag("NM") if r.has_tag("NM") else "?"))
            print("    neighbor mismatches (+/-6bp):", neighbor_detail(r, True))
    bam.close()
