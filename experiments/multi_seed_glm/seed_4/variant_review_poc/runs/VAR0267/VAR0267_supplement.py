import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr5"
POS = 157631833  # 1-based
REF, ALT = "G", "A"
idx0 = POS - 1
W = 60
win = range.POS if False else list(range(POS - W, POS + W + 1))
winset = set(win)

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bf = opener()
    # collect every aligned (read, querypos) over the window
    obs = {}   # rp1 -> {base: [ (qpos, bq, readobj) ] , depth}
    reads_seen = []
    for pile in bf.pileup(CHROM, win[0] - 1, win[-1] + 1, min_base_quality=0, truncate=False):
        rp1 = pile.reference_pos + 1
        if rp1 not in winset:
            continue
        d = obs.setdefault(rp1, {"depth": 0, "bases": {}})
        for r in pile.pileups:
            if r.alignment.is_secondary or r.alignment.is_supplementary or r.alignment.is_duplicate or r.alignment.is_unmapped:
                continue
            if r.is_refskip or r.is_del or r.alignment.query_sequence is None:
                continue
            qpos = r.query_position
            base = r.alignment.query_sequence[qpos]
            bq = r.alignment.query_qualities[qpos] if r.alignment.query_qualities else -1
            d["depth"] += 1
            d["bases"].setdefault(base, []).append((r.alignment, qpos, bq))
    # consensus per position: majority base (and its fraction)
    consensus = {}
    for rp1, d in sorted(obs.items()):
        if not d["bases"]:
            continue
        best_base, best_l = max(d["bases"].items(), key=lambda kv: len(kv[1]))
        consensus[rp1] = (best_base, len(best_l) / max(1, d["depth"]), d["depth"])
    ref_win = consensus.get(POS, ("?", 0, 0))
    print(f"== {label} == consensus at {POS}: {ref_win}")
    # alt reads and their window mismatch profiles
    for rp1, d in sorted(obs.items()):
        alts = d["bases"].get(ALT, [])
        for a, qpos, bq in alts:
            if rp1 != POS:
                continue
            seq = a.query_sequence
            mism = []
            for qs, rs in a.get_aligned_pairs():
                if qs is None or rs is None:
                    continue
                rp = rs + 1
                if rp not in consensus:
                    continue
                cbase, cfrac, cdepth = consensus[rp]
                if cfrac < 0.5 or cdepth < 5:
                    continue  # unstable consensus position, skip
                if rp == POS:
                    continue
                if seq[qs] != cbase:
                    mism.append((rp, cbase, seq[qs]))
            quals = a.query_qualities
            print({
                "name": a.query_name, "start": a.reference_start + 1,
                "strand": "-" if a.is_reverse else "+", "mq": a.mapping_quality,
                "alt_bq": bq, "qpos": qpos, "qlen": len(seq),
                "dist_end": min(qpos, len(seq) - 1 - qpos),
                "nm": a.get_tag("NM") if a.has_tag("NM") else None,
                "window_mismatches_vs_consensus": mism,
                "cigar": a.cigarstring,
            })