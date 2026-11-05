#!/usr/bin/env python3
"""Custom read-level view for VAR0204 chr3:133812997 C>G.
Adds: flanking-position pileup (+/-10bp), per-alt-read detail (mate/insert), and
local sequence context around the site.
pysam get_aligned_pairs yields (query_pos, ref_pos).
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr3", 133812997
VPOS0 = POS - 1


def bases_at(read):
    qmap = {}
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos is not None and qpos is not None:
            qmap[rpos] = (read.query_sequence[qpos], read.query_qualities[qpos])
    return qmap


def main():
    tf = open_tumor()
    reads = [r for r in tf.fetch(CHROM, VPOS0 - 10, VPOS0 + 11)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]

    # ---- position pileup +/-10bp; infer ref base by majority at each position
    print("== Tumor pileup, +/-10 bp (ref inferred as majority base) ==")
    for p in range(VPOS0 - 10, VPOS0 + 11):
        cnt = collections.Counter()
        bq = collections.defaultdict(list)
        for r in reads:
            qm = bases_at(r)
            if p in qm:
                b, q = qm[p]
                cnt[b] += 1
                bq[b].append(q)
            elif p >= getattr(r, "reference_start", 0) and p < r.reference_end:
                cnt["del/skip"] += 1
        if cnt:
            ref = cnt.most_common(1)[0][0]
            nonref = sum(c for k, c in cnt.items() if k != ref and k != "del/skip")
            line = f"  pos {p+1} ref={ref}: " + ", ".join(f"{k}:{v}" for k, v in cnt.most_common())
            nonref_bq = "; ".join(f"{k} BQ={sorted(bq[k])}" for k in cnt if k != ref and k != "del/skip")
            if nonref_bq:
                line += f"   [non-ref: {nonref_bq}]"
            print(line)

    # ---- alt reads detail
    alt_reads = []
    for r in reads:
        qm = bases_at(r)
        if VPOS0 in qm and qm[VPOS0][0] == "G":
            alt_reads.append((r, qm))
    print(f"\n== Alt-read detail (n={len(alt_reads)}) ==")
    orient = collections.Counter()
    for r, qm in alt_reads:
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        end_dist = r.reference_end - 1 - VPOS0 if not r.is_reverse else VPOS0 - r.reference_start
        orient[(r.is_read1, r.is_reverse, r.mate_is_reverse)] += 1
        # other mismatches vs inferred local consensus (simple: read BQ-weighted)
        print(f"  {r.query_name} strand={'-' if r.is_reverse else '+'} start={r.reference_start+1} "
              f"end={r.reference_end} NM={nm} TLEN={r.template_length} MQ={r.mapping_quality} "
              f"BQ@var={qm[VPOS0][1]} mateStart~{r.next_reference_start+1}")
    print("  orientation counts (read1?, read_reverse, mate_reverse):", dict(orient))

    # distance of alt reads' positions from local reference context: check same-position alt on neighbors is absent (done above)

    # ---- reference context around site from read consensus (majority base per position +/-30)
    print("\n== Local context (majority base per position, +/-30 bp) ==")
    ctx = ""
    for p in range(VPOS0 - 30, VPOS0 + 31):
        cnt = collections.Counter()
        for r in reads:
            qm = bases_at(r)
            if p in qm:
                cnt[qm[p][0]] += 1
        ctx += cnt.most_common(1)[0][0] if cnt else "N"
    print("  ", ctx)
    print(f"   pos of variant in this string: {31} (1-based), ref base = {ctx[30]}")
    tf.close()

    # ---- normal
    nf = open_normal()
    nreads = [r for r in nf.fetch(CHROM, VPOS0 - 30, VPOS0 + 31)
              if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]
    nalt = 0
    for r in nreads:
        qm = bases_at(r)
        if VPOS0 in qm and qm[VPOS0][0] == "G":
            nalt += 1
    print(f"\n== Normal (+/-30bp window): primary reads={len(nreads)}, G-supporting={nalt} ==")
    nf.close()


if __name__ == "__main__":
    main()