#!/usr/bin/env python
"""BQ-conditional error rates and read-length context for VAR0305."""
import sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 150404179
POS0 = POS - 1
HALFW = 500

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    for tag, bam in (("tumor", bt), ("normal", bn)):
        # consensus
        cmap = {}
        depth_by_pos = {}
        for col in bam.pileup(CHROM, POS0 - HALFW, POS0 + HALFW + 1, truncate=False, stepper="nofilter",
                              max_depth=2000, min_base_quality=0, ignore_overlaps=False):
            cnt = collections.Counter()
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                q = pr.query_position
                if q is None or a.query_sequence is None or q >= len(a.query_sequence):
                    continue
                cnt[a.query_sequence[q].upper()] += 1
            if cnt:
                cmap[col.reference_pos] = cnt.most_common(1)[0][0]
                depth_by_pos[col.reference_pos] = sum(cnt.values())
        # per-BQ error accounting
        base_by_bq = collections.Counter()
        err_by_bq = collections.Counter()
        err_by_bq_type = collections.Counter()
        for col in bam.pileup(CHROM, POS0 - HALFW, POS0 + HALFW + 1, truncate=False, stepper="nofilter",
                              max_depth=2000, min_base_quality=0, ignore_overlaps=False):
            cons = cmap.get(col.reference_pos)
            if cons is None:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                q = pr.query_position
                if q is None or a.query_sequence is None or q >= len(a.query_sequence):
                    continue
                b = a.query_sequence[q].upper()
                bq = int(a.query_qualities[q]) if a.query_qualities is not None else 0
                base_by_bq[bq] += 1
                if b != cons:
                    err_by_bq[bq] += 1
                    err_by_bq_type[(cons, b)] += 1
        tot = sum(base_by_bq.values())
        print(f"=== {tag} (+/-{HALFW}bp) ===")
        print("errors by BQ: ", [(bq, err_by_bq[bq], base_by_bq[bq], f"{err_by_bq[bq]/base_by_bq[bq]:.4f}") for bq in sorted(err_by_bq)][:16])
        print("top error types:", [(f"{c}>{b}", v) for (c, b), v in err_by_bq_type.most_common(10)])
        # read aligned-length distribution at the site
        lens = []
        for a in bam.fetch(CHROM, POS0, POS0 + 1):
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            if a.get_aligned_pairs() and a.query_sequence is not None:
                qpos = None
                for q, r in a.get_aligned_pairs():
                    if q is not None and r == POS0:
                        qpos = q
                        break
                if qpos is None:
                    continue
                lens.append(len(a.query_sequence))
        print("read query-length at site: med", st.median(lens), "min", min(lens), "max", max(lens), "n", len(lens),
              "short(<80bp):", sum(1 for x in lens if x < 80))
        print("query-len histogram:", dict(sorted(collections.Counter(lens).items())[:12]))
    bt.close(); bn.close()

main()