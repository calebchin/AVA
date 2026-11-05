#!/usr/bin/env python
"""Follow-up: do the same reads carry T at neighboring A sites (+2,+3,-2)?
Also: forward-strand (read1) power in the NORMAL at the site."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr2", 99761202
pos0 = POS - 1


def retry_fetch(bam, chrom, start, end, attempts=6):
    import time
    last = None
    for i in range(attempts):
        try:
            return list(bam.fetch(chrom, start, end))
        except Exception as e:
            last = repr(e); time.sleep(3 * (i + 1))
    raise RuntimeError(f"fetch failed: {last}")


def base_at(aln, p):
    if aln.cigartuples is None:
        return None, None, None
    rpos = aln.reference_start
    qoff = 0
    for op, ln in aln.cigartuples:
        if op in (4, 5):
            qoff += ln
        elif op == 1:
            qoff += ln
        elif op in (0, 7, 8):
            if rpos <= p < rpos + ln:
                q = qoff + (p - rpos)
                seq = aln.query_sequence
                b = seq[q].upper() if (seq and q < len(seq)) else None
                return b, None, q
            rpos += ln; qoff += ln
        elif op in (2, 3):
            if rpos <= p < rpos + ln:
                return None, None, None
            rpos += ln
    return None, None, None


def run(tag, bam, window=10):
    print(f"\n########## {tag} ##########")
    reads = retry_fetch(bam, CHROM, pos0 - 100, pos0 + 1 + window)
    # span reads only
    span = [a for a in reads if a.reference_start <= pos0 < a.reference_end]
    print(f"reads spanning site: {len(span)}")
    for p in range(pos0 - 3, pos0 + window + 1):
        t_reads = []
        tot_fwd = tot_rev = 0
        for aln in span:
            b, _, _ = base_at(aln, p if p < pos0 else p)
            if b is None:
                continue
            if aln.is_reverse: tot_rev += 1
            else: tot_fwd += 1
            if b == "T":
                t_reads.append((aln.query_name, aln.reference_start,
                                '+' if not aln.is_reverse else '-',
                                'r1' if aln.is_read1 else 'r2'))
        if t_reads:
            print(f"  p={p - pos0:+d}: T-support {len(t_reads)}/{tot_fwd + tot_rev} "
                  f"(fwd_reads={tot_fwd}, rev_reads={tot_rev}) -> {t_reads}")
    # strand split of coverage across +/-10 window
    return


def main():
    bt = bam_access.open_tumor(); run("TUMOR", bt); bt.close()
    bn = bam_access.open_normal(); run("NORMAL", bn); bn.close()


if __name__ == "__main__":
    main()