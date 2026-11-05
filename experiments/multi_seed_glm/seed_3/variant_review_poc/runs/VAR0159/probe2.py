import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 188956628 - 1  # 0-based
REF, ALT = 'G', 'T'
WIN = 30

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    reads = [r for r in fh.fetch("chr3", POS - WIN, POS + WIN + 1)
             if not r.is_unmapped and r.mapping_quality >= 20 and not r.is_duplicate and not r.is_secondary and not r.is_supplementary]
    print("=====", name, "primary reads in window:", len(reads), "=====")
    # true mismatch columns using with_seq (ref base oriented to reference strand)
    col = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in reads:
        seq = r.query_sequence
        if seq is None:
            continue
        for qpos, rpos, refb in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if rpos is None or qpos is None or refb is None:
                continue
            if POS - 10 <= rpos <= POS + 10:
                qbase = seq[qpos].upper()
                if qbase != refb.upper():
                    col[rpos - POS][ (qbase, refb.upper()) ].append((r.query_qualities[qpos], r.is_reverse, r.query_name, r.reference_start))
    for rel in sorted(col):
        for mm, obs in col[rel].items():
            if len(obs) >= 2:
                qs = sorted(o[0] for o in obs)
                fwd = sum(1 for o in obs if not o[1]); rev = len(obs) - fwd
                starts = sorted(set(o[3] for o in obs))
                print(f"  rel={rel:+d} {mm[1]}>{mm[0]} n={len(obs)} bq={qs} fwd/rev={fwd}/{rev} starts={len(starts)}")
    # alt reads at locus with full read summary incl mate start
    for r in reads:
        seq = r.query_sequence or ""
        qpos = idx = None
        bp = r.get_reference_positions()
        if POS in bp:
            idx = bp.index(POS)
        if idx is None:
            continue
        b = seq[idx].upper()
        qv = r.query_qualities[idx]
        if b == ALT:
            # mismatches on this read within +/-10 excluding locus
            mms = []
            for q2, r2, rb2 in r.get_aligned_pairs(matches_only=True, with_seq=True):
                if r2 is None or q2 is None or r2 == POS:
                    continue
                if abs(r2 - POS) <= 10 and r.query_sequence[q2].upper() != rb2.upper():
                    mms.append((r2 - POS, r.query_sequence[q2].upper() + ">" + rb2.upper(), r.query_qualities[q2]))
            print(f"  ALTREAD start={r.reference_start} end={r.reference_end} mapq={r.mapping_quality} bq@loc={qv} rev={r.is_reverse} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} mate_start={r.next_reference_start} mismatches={mms}")
    # ref read mismatch rate vs read position (are errors position-clustered?)
    tot_mm = 0; tot_b = 0
    for r in reads:
        seq = r.query_sequence
        if seq is None: continue
        for q2, r2, rb2 in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if r2 is None or q2 is None: continue
            if seq[q2].upper() != rb2.upper():
                tot_mm += 1
            tot_b += 1
    print(f"  window mismatch rate {tot_mm}/{tot_b} = {tot_mm/max(tot_b,1):.4f}")