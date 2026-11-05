"""Custom read-level check for VAR0157 chr15:50509430 C>G.
Adds: mate status/coord of alt reads, local sequence context around the locus,
per-base pileup in a +/-15bp window (to spot neighbor artifact signature),
and whether alt base is the last aligned base of each read."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
from collections import Counter

CHROM, POS0, REF, ALT = "chr15", 50509430 - 1, "C", "G"


def window_pileup(fh, center0, width=15):
    rows = []
    for p in range(center0 - width, center0 + width + 1):
        cnt = Counter()
        for rd in fh.fetch(CHROM, p, p + 1):
            if rd.is_del or rd.is_reference_skip or rd.is_unmapped or rd.is_duplicate:
                continue
            qpos = rd.query_position if rd.query_position is not None else None
            # get base at p
            base = None
            for qp, rp in rd.get_aligned_pairs(matches_only=True):
                if rp == p:
                    base = rd.query_sequence[qp]
                    break
            if base:
                cnt[(base, rd.is_reverse)] += 1
        rows.append((p, dict(cnt)))
    return rows


def main():
    tf, nf = open_tumor(), open_normal()
    print("=== TUMOR: reads carrying ALT (C>G) at %s:%d ===" % (CHROM, POS0 + 1))
    for rd in tf.fetch(CHROM, POS0, POS0 + 1):
        pairs = rd.get_aligned_pairs(matches_only=True)
        qp = None
        for q, r in pairs:
            if r == POS0:
                qp = q
        if qp is None or rd.query_sequence[qp] != ALT:
            continue
        base = rd.query_sequence[qp]
        bq = rd.query_qualities[qp]
        first, last = rd.reference_start, rd.reference_end - 1
        # neighbors on the read
        ctx = {}
        for q, r in pairs:
            if r is not None and abs(r - POS0) <= 3 and 0 <= q < len(rd.query_sequence):
                ctx[r] = rd.query_sequence[q]
        print("read=%s strand=%s mapq=%d bq=%d refspan=%d-%d (len %d) posIdx=%s nm=%d softclip=(%d,%d) dup=%s mateRef=%s matePos=%s mateUnmapped=%s proper=%s ctx=%s"
              % (rd.query_name, "-" if rd.is_reverse else "+", rd.mapping_quality, bq,
                 first + 1, last + 1, rd.query_length, qp, rd.get_tag("NM") if rd.has_tag("NM") else None,
                 rd.query_alignment_start, len(rd.query_sequence) - rd.query_alignment_end,
                 rd.is_duplicate, rd.next_reference_name if rd.next_reference_name else "?", rd.next_reference_start + 1,
                 rd.mate_is_unmapped, rd.is_proper_pair, ctx))

    print("\n=== TUMOR window pileup (+/-15bp): pos fwd(ref) rev(ref) fwd(other) rev(other) ===")
    for p, cnt in window_pileup(tf, POS0):
        line = "%d(%+d): " % (p + 1, p - POS0)
        for b in "ACGT":
            f = cnt.get((b, False), 0); r = cnt.get((b, True), 0)
            if f or r:
                line += "%s:f%d/r%d " % (b, f, r)
        print(line)

    print("\n=== NORMAL window pileup (+/-15bp) ===")
    for p, cnt in window_pileup(nf, POS0):
        line = "%d(%+d): " % (p + 1, p - POS0)
        for b in "ACGT":
            f = cnt.get((b, False), 0); r = cnt.get((b, True), 0)
            if f or r:
                line += "%s:f%d/r%d " % (b, f, r)
        print(line)

    tf.close(); nf.close()


if __name__ == "__main__":
    main()