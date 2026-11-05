import sys, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")

def run():
    import bam_access
    bt = bam_access.open_tumor()
    targets = [18745234, 18745235, 18745236, 18745241, 18745247, 18745250, 18745251]
    alt_starts = {18745183, 18745216, 18745227, 18745233}
    res = {}
    for p in targets:
        ids, tot, from_alt = [], 0, 0
        for col in bt.pileup("chr3", p-1, p, truncate=True, stepper="nofilter",
                             max_depth=100000, min_base_quality=0):
            if col.reference_pos != p-1: continue
            for pr in col.pileups:
                aln = pr.alignment
                if pr.query_position is None or aln.query_sequence is None: continue
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
                tot += 1
                if aln.query_sequence[pr.query_position].upper() == "A":
                    bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
                    st = int(aln.reference_start)
                    ids.append((st, "-" if aln.is_reverse else "+", bq))
                    if st in alt_starts: from_alt += 1
        res[p] = (tot, ids, from_alt)
        print(p, "depth", tot, "fromalt", from_alt, "A-reads(ref_start,strand,bq):", ids)

    # mismatch offsets on each alt read
    try:
        refseq = bt.get_reference_sequence(bt.get_tid("chr3")).upper()
    except Exception:
        refseq = None
    print("refseq_fetched:", bool(refseq and len(refseq) > 0))
    var_pos0 = 18745243
    seen = set()
    for aln in bt.fetch("chr3", var_pos0, var_pos0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
        if aln.query_sequence is None: continue
        st = int(aln.reference_start)
        if st not in alt_starts or st in seen: continue
        seen.add(st)
        qpos_var = aln.query_sequence.find("A") if False else None
        # find variant query pos via pileup info stored earlier
        quals = aln.query_qualities
        qpos_var = {18745183: 60, 18745216: 27, 18745227: 16, 18745233: 10}[st]
        mm = []
        if refseq:
            for qp, rp in aln.get_aligned_pairs():
                if qp is None or rp is None: continue
                if rp >= len(refseq): continue
                rb = aln.query_sequence[qp].upper()
                if rb != refseq[rp]:
                    mm.append((qp, rp + 1, rb, int(quals[qp]) if quals else None))
        print("ALT read start=%d len=%s rev=%s NM=%s var_qpos=%d read_len=%s" % (
            st, aln.query_length, aln.is_reverse,
            aln.get_tag("NM") if aln.has_tag("NM") else "?", qpos_var, aln.query_length))
        for qp, rp, rb, bq in mm:
            print("   q=%d refpos=%d base=%s bq=%s off_from_var=%+d" % (qp, rp, rb, bq, qp - qpos_var))
    bt.close()
    return res

for attempt in range(5):
    try:
        run()
        break
    except Exception as e:
        print("attempt", attempt, "failed:", type(e).__name__, str(e)[:200])
        time.sleep(8)
