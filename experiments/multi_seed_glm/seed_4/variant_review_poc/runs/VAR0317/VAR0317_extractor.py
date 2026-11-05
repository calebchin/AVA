"""Custom deep-dive for VAR0317 chr18:44569722 G>T.

Changes vs shared extractor:
  - dumps full per-read detail (name, start/end, strand, CIGAR, BQ/MQ/NM, query offset)
    for every non-ref read at the site in tumor and normal
  - window census: for +/-30bp, per-reference-position non-majority base counts
  - per-read non-majority mismatch burden inside the window, to test whether scattered
    mismatched bases concentrate in the alt reads (noisy-read signature)
"""
import sys
from collections import defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF = "chr18", 44569722, "G"
W = 30


def profile(sample, fh):
    print(f"===== {sample} =====")
    alt_reads = []
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        qp = None
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos == POS - 1:
                qp = qpos
                break
        if qp is None:
            continue
        base = r.query_sequence[qp].upper()
        if base != REF.upper():
            alt_reads.append({
                "name": r.query_name, "start": r.reference_start + 1, "end": r.reference_end,
                "strand": "-" if r.is_reverse else "+", "base": base,
                "bq": int(r.query_qualities[qp]), "mapq": r.mapping_quality,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "cigar": r.cigarstring, "q_offset": qp, "read_len": r.query_length,
                "lane_tile": "/".join(r.query_name.split(":")[:5]),
            })
    print(f"non-ref reads at {POS}: {len(alt_reads)}")
    for a in alt_reads:
        print("  ", a)

    tally = {}
    for r in fh.fetch(CHROM, POS - 1 - W, POS + W):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if POS - 1 - W <= rpos <= POS + W - 1:
                tally.setdefault(rpos + 1, defaultdict(int))[r.query_sequence[qpos].upper()] += 1

    names = {a["name"] for a in alt_reads}
    print("per-read non-majority mismatch counts within +/-30bp window:")
    for r in fh.fetch(CHROM, POS - 1 - W, POS + W):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        n = 0
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if POS - 1 - W <= rpos <= POS + W - 1:
                cc = tally.get(rpos + 1)
                if cc:
                    maj = max(cc, key=cc.get)
                    if r.query_sequence[qpos].upper() != maj:
                        n += 1
        if n:
            print(f"   {r.query_name}: {n}; alt_read={r.query_name in names}")

    print("window positions with non-majority bases:")
    for rp in sorted(tally):
        c = tally[rp]
        tot = sum(c.values())
        maj = max(c, key=c.get)
        if tot - c[maj] > 0:
            others = {k: v for k, v in c.items() if k != maj}
            print(f"   pos{rp}: maj={maj} {c[maj]}/{tot} others={others}")


profile("TUMOR", open_tumor())
profile("NORMAL", open_normal())