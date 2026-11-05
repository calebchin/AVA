"""Custom read-level view for VAR0106 chr2:26144683 A>G."""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 26144683, "A", "G"
POS0 = POS - 1  # 0-based

t = open_tumor()
n = open_normal()

for label, bam in (("TUMOR", t), ("NORMAL", n)):
    print("=" * 30, label)
    reads = [r for r in bam.fetch(CHROM, POS0 - 1, POS0 + 2) if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
    print(f"primary reads overlapping: {len(reads)}")
    print("read lengths:", collections.Counter(r.query_length for r in reads))
    print("NM dist (all):", collections.Counter(r.get_tag("NM") if r.has_tag("NM") else None for r in reads))
    print("CIGAR prefix types:", collections.Counter(r.cigarstring.split('M')[0] + 'M' if r.cigarstring else '?' for r in reads))
    base_cnt = collections.Counter()
    for r in reads:
        qpos = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            base_cnt["del/skip"] += 1
        else:
            base_cnt[r.query_sequence[qpos]] += 1
    print("bases at site:", dict(base_cnt))

    # window pileup +-30bp: how much noise is there in this region
    win = collections.defaultdict(collections.Counter)
    for p in bam.pileup(CHROM, POS0 - 40, POS0 + 41, truncate=False, min_base_quality=20, min_mapping_quality=0):
        for pr in p.pileups:
            if pr.is_del or pr.is_refskip:
                win[p.reference_pos + 1]["del"] += 1
            else:
                win[p.reference_pos + 1][pr.alignment.query_sequence[pr.query_position]] += 1
    noise = []
    for pos in sorted(win):
        c = win[pos]
        tot = sum(v for k, v in c.items() if k != "del")
        top = c.most_common(1)[0][0]
        for k, v in c.items():
            if k in ("del", top, "N"):
                continue
            if v >= 1 and pos != POS:
                noise.append((pos, k, v, tot))
        if pos == POS:
            print(f">>> site pos {pos}: {dict(c)} depth~{tot}")
    print("non-major alleles in +-40bp window (excl site):", noise[:40])

    if label == "TUMOR":
        print("--- ALT read detail ---")
        for r in reads:
            qpos = None
            for qp, rp in r.get_aligned_pairs():
                if rp == POS0:
                    qpos = qp
                    break
            if qpos is not None and r.query_sequence and r.query_sequence[qpos] == ALT:
                print("read", r.query_name, "start1", r.reference_start + 1, "qlen", r.query_length,
                      "cigar", r.cigarstring, "rev", r.is_reverse, "MQ", r.mapping_quality,
                      "NM", r.get_tag("NM") if r.has_tag("NM") else None,
                      "BQ@site", r.query_qualities[qpos], "qpos_in_read", qpos,
                      "dist_to_ends", min(qpos, r.query_length - 1 - qpos),
                      "start_cluster", r.reference_start + 1)
        # consensus context around site from ref reads (fwd and rev)
        fwd = [r for r in reads if not r.is_reverse]
        print("site-context: fwd reads", len(fwd), "rev reads", len(reads) - len(fwd))
        # local sequence context from one long read
        for r in reads:
            if r.query_length >= 90:
                qpos = None
                for qp, rp in r.get_aligned_pairs():
                    if rp == POS0:
                        qpos = qp
                        break
                if qpos is not None:
                    print("context read", r.query_name, "local seq:", r.query_sequence[max(0,qpos-12):qpos+13])
                    break