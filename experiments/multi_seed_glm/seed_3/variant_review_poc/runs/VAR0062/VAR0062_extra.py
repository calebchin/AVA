import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 28800268
POS0 = POS - 1

def scan(tag, fh):
    # window +/- 30bp: count mismatches per read across window, and non-consensus
    # positions to see whether alt reads carry extra local mismatches (context misalignment)
    win_counts = collections.Counter()
    nreads = 0
    altread_nonvar_mismatch = 0
    refread_mismatches = collections.Counter()
    alt_read_total_mismatch = 0
    for rd in fh.fetch("chr14", POS0 - 30, POS0 + 30):
        if rd.is_unmapped or rd.mapping_quality < 20:
            continue
        if rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
            continue
        nreads += 1
        seq = rd.query_sequence
        quals = rd.query_qualities
        has_alt = False
        mism = 0
        for qpos, rpos in rd.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None:
                continue
            if abs(rpos - POS0) > 30:
                continue
            win_counts[(rpos, seq[qpos])] += 1
            if rpos == POS0:
                if seq[qpos] == "T":
                    has_alt = True
                    alt_read_total_mismatch = max(alt_read_total_mismatch, 0)
                continue
            # rough mismatch check vs local consensus later; just record
            mism += 0
        # count mismatches against the tumor's own pileup consensus in window
    # consensus per position (majority)
    cons = {}
    for (rpos, base), c in win_counts.items():
        if rpos not in cons or c > cons[rpos][0]:
            cons[rpos] = (c, base)
    consbase = {r: b for r, (c, b) in cons.items()}
    # per-read mismatch count vs consensus
    per_read = []
    nonvar_tot = 0
    nref = 0
    for rd in fh.fetch("chr14", POS0 - 30, POS0 + 30):
        if rd.is_unmapped or rd.mapping_quality < 20:
            continue
        if rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
            continue
        seq = rd.query_sequence
        mismatch = 0
        has_alt = False
        for qpos, rpos in rd.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None or abs(rpos - POS0) > 30:
                continue
            cb = consbase.get(rpos)
            if cb and seq[qpos] != cb:
                mismatch += 1
            if rpos == POS0 and seq[qpos] == "T":
                has_alt = True
        if has_alt:
            nonvar_tot += mismatch
            per_read.append(("alt", mismatch))
        else:
            nref += 1
    print(f"{tag}: reads={nreads} ref_reads={nref} alt_reads={len([p for p in per_read if p[0]=='alt'])} "
          f"mean_nonvariant_mismatches_alt_reads={nonvar_tot/max(1,len([p for p in per_read if p[0]=='alt'])):.2f}")
    print(f"{tag} nonconsensus positions in +/-30 window (pos,count,frac_reads):")
    for rpos in sorted(cons):
        tot = sum(c for (rp, b), c in win_counts.items() if rp == rpos)
        c, b = cons[rpos]
        nonmaj = tot - c
        if nonmaj > 0:
            print(f"   {rpos+1}: nonmajority={nonmaj} majority_base={b} coverage~={tot}")

print("TUMOR window scan (alt reads' extra mismatches = misalignment signal):")
scan("tumor", open_tumor())
print()
print("NORMAL window scan:")
scan("normal", open_normal())