import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

chrom, pos0, pos1 = "chr12", 130085081, 130085082

t = open_tumor(); n = open_normal()
for name, f in (("tumor", t), ("normal", n)):
    fwd = rev = 0
    ref_nm, alt_nm, other = [], [], 0
    starts_ref, starts_alt = set(), set()
    for rd in f.fetch(chrom, pos0, pos1):
        if rd.is_duplicate or rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
            continue
        seq = rd.query_sequence
        quals = rd.query_qualities
        a = rd.alignment_position_at_query(pos0) if hasattr(rd, "alignment_position_at_query") else None
        # find base at pos via get_pairs
        base = q = None
        for qp, rp in rd.get_aligned_pairs():
            if rp == pos0 and qp is not None:
                if not rd.is_reverse:
                    base = seq[qp]; q = quals[qp]
                else:
                    base = rd.query_sequence[qp]; q = quals[qp]
                break
        if base is None:
            continue
        if base == "T":
            ref_nm.append(rd.get_tag("NM")); starts_ref.add(rd.reference_start)
            if rd.is_reverse: rev += 1
            else: fwd += 1
        elif base == "C":
            alt_nm.append(rd.get_tag("NM")); starts_alt.add(rd.reference_start)
            if rd.is_reverse: rev += 1
            else: fwd += 1
        else:
            other += 1
    print(name, "refT=%d altC=%d other=%d fwd=%d rev=%d" % (len(ref_nm), len(alt_nm), other, fwd, rev))
    if ref_nm: print("  ref NM med=%s mean=%.2f max=%s ; ref distinct starts=%d" % (statistics.median(ref_nm), statistics.mean(ref_nm), max(ref_nm), len(starts_ref)))
    if alt_nm: print("  alt NM med=%s mean=%.2f max=%s ; alt distinct starts=%d" % (statistics.median(alt_nm), statistics.mean(alt_nm), max(alt_nm), len(starts_alt)))
    # alt fragment start overlap with ref starts
    print("  alt starts also seen among ref-start positions: %d/%d" % (len(starts_alt & starts_ref), len(starts_alt)))
t.close(); n.close()
