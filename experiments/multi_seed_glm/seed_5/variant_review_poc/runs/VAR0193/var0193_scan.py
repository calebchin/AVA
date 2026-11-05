import sys, time
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
pos0 = 105325196  # 0-based for chr10:105325197
win_start, win_end = pos0-45, pos0+46
which = sys.argv[1]

def one_pass():
    f = open_tumor() if which == "tumor" else open_normal()
    alt_reads, ref_count, covered = [], 0, 0
    try:
        for r in f.fetch("chr10", win_start, win_end):
            if r.is_unmapped or r.mapping_quality < 20 or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            qpos = None
            for p, q in r.get_aligned_pairs():
                if p is not None and q == pos0:
                    qpos = p; break
            if qpos is None: continue
            covered += 1
            base = r.query_sequence[qpos].upper()
            bq = r.query_qualities[qpos]
            if base == 'G':
                alt_reads.append({"strand": "-" if r.is_reverse else "+", "bq": bq,
                                  "mq": r.mapping_quality, "read_start_minus_site_start": r.reference_start - pos0 + 1,
                                  "nm_tot": r.get_tag('NM') if r.has_tag('NM') else None})
            else:
                ref_count += 1
    finally:
        f.close()
    return covered, ref_count, alt_reads

prev = None
for attempt in range(6):
    try:
        cov, rc, alts = one_pass()
    except Exception as e:
        print(f"attempt {attempt+1}: ERR {type(e).__name__} {str(e)[:80]}"); time.sleep(2); continue
    print(f"attempt {attempt+1}: covered={cov} ref={rc} alt={len(alts)} altStarts={sorted(a['read_start_minus_site_start'] for a in alts)}")
    if prev is not None and (cov, rc, len(alts)) == prev and cov >= 40:
        print(which, "STABLE ->", f"depth~{cov} ref={rc} altG={len(alts)}")
        for a in sorted(alts, key=lambda x: x["read_start_minus_site_start"]): print("   ", a)
        sys.exit(0)
    prev = (cov, rc, len(alts)); time.sleep(1)
print(which, "UNSTABLE after 6 attempts")
