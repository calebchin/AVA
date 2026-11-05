#!/usr/bin/env python
"""Deep probe of chr2:99761202 A>T (VAR0108)."""
import sys, os, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr2", 99761202
pos0 = POS - 1


def retry_fetch(bam, chrom, start, end, attempts=6):
    last = None
    for i in range(attempts):
        try:
            return list(bam.fetch(chrom, start, end))
        except Exception as e:
            last = repr(e)
            import time; time.sleep(3 * (i + 1))
    raise RuntimeError(f"fetch failed: {last}")


def base_at(aln, p):
    """(base, bq, qpos, op_at_p) where op is 0=M 2=D 3=N."""
    if aln.cigartuples is None:
        return None, None, None, None
    rpos = aln.reference_start
    qoff = 0
    for op, ln in aln.cigartuples:
        if op in (4, 5):        # soft/hard clip -> query only
            qoff += ln
        elif op == 1:           # insertion -> query only
            qoff += ln
        elif op in (0, 7, 8):   # M/=/X
            if rpos <= p < rpos + ln:
                q = qoff + (p - rpos)
                seq = aln.query_sequence
                qs = aln.query_qualities
                b = seq[q].upper() if (seq and q < len(seq)) else None
                bq = int(qs[q]) if (qs is not None and q < len(qs)) else None
                return b, bq, q, 0
            rpos += ln; qoff += ln
        elif op in (2, 3):      # D / N -> ref only
            if rpos <= p < rpos + ln:
                return None, None, None, op
            rpos += ln
        elif op == 6:
            return None, None, None, 6
        else:
            return None, None, None, op
    return None, None, None, None


def run(tag, bam):
    print(f"\n########## {tag} ##########")
    reads = retry_fetch(bam, CHROM, pos0 - 400, pos0 + 1)
    print(f"reads overlapping fetch window: {len(reads)}")

    # A) CIGAR op at pos0 for every read (primary only, not duplicates)
    op_counter = Counter()
    dlen = Counter()
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary:
            continue
        b, bq, q, op = base_at(aln, pos0)
        op_counter[op] += 1
        if op in (2, 3):
            # find the D/N op length
            rpos = aln.reference_start
            for o, ln2 in aln.cigartuples:
                if o in (0, 2, 3):
                    if rpos <= pos0 < rpos + ln2:
                        dlen[(o, ln2)] += 1
                        break
                    rpos += ln2
    print(f"CIGAR op at site (primary reads): {dict(op_counter)}")
    print(f"D/N ops spanning site with lengths: {dict(dlen)}")

    # B) consensus context from reads with a called base
    for window in (15, 6):
        consensus = []
        for p in range(pos0 - window, pos0 + window + 1):
            c = Counter()
            for aln in reads:
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                b, _, _, _ = base_at(aln, p)
                if b:
                    c[b] += 1
            consensus.append("".join(f"{b}{n}".replace("", "") for b, n in c.most_common()) or "-")
        ctx = []
        for p, s in zip(range(pos0 - window, pos0 + window + 1), consensus):
            mark = "*" if p == pos0 else " "
            ctx.append(f"{'-' if p==pos0 else mark}")

        # simpler: build string of majority bases
        maj = []
        mino = []
        for p in range(pos0 - window, pos0 + window + 1):
            c = Counter()
            for aln in reads:
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                    continue
                b, _, _, _ = base_at(aln, p)
                if b:
                    c[b] += 1
            tot = sum(c.values())
            mb, mn = c.most_common(1)[0]
            second = c.most_common(2)
            maj.append(mb)
            if len(second) > 1 and second[1][1] > 0:
                mino.append(f"{p - pos0}:{second[1][0]}={second[1][1]}/{tot}")
        print(f"majority sequence pos0{-window:+d}..pos0{+window:+d}: {''.join(maj)}")
        print(f"  minority observations: {mino}")
        print(f"  (site pos0 is offset {window} in that string, marked here: "
              f"{''.join('*' if p == pos0 else '.' for p in range(pos0-window, pos0+window+1))})")

    # C) alt reads detail
    print("\n-- reads with T at the site (primary) --")
    for aln in reads:
        b, bq, q, op = base_at(aln, pos0)
        if b == "T" and not (aln.is_secondary or aln.is_supplementary):
            qlen = aln.query_length or 0
            cyc_lo, cyc_hi = q + 1, qlen - q
            try:
                mate_ref = aln.next_reference_start
            except Exception:
                mate_ref = None
            print(f"  qname={aln.query_name} strand={'+' if not aln.is_reverse else '-'} "
                  f"read1={aln.is_read1} read2={aln.is_read2} start={aln.reference_start} "
                  f"cigar={aln.cigarstring} qpos={q} end_dist={min(q, qlen-1-q)} BQ={bq} "
                  f"MAPQ={aln.mapping_quality} NM_tags:")
            try:
                print(f"    NM={aln.get_tag('NM')} mlen={aln.get_tag('ML') if aln.has_tag('ML') else '-'} "
                      f"isize={aln.template_length} mate={mate_ref} flag={aln.flag}")
            except Exception:
                pass
            # mismatches locations using MD tag
            if aln.has_tag("MD"):
                print(f"    MD={aln.get_tag('MD')}")

    # ref reads strand split and BQ distribution, and reads sharing start sites
    print("\n-- pileup detail at site --")
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary:
            continue
        b, bq, q, op = base_at(aln, pos0)
        if b == "A":
            print(f"  refA: start={aln.reference_start} strand={'+' if not aln.is_reverse else '-'} "
                  f"read1={aln.is_read1} read2={aln.is_read2} BQ={bq} MAPQ={aln.mapping_quality} "
                  f"end_dist={min(q, (aln.query_length or 1)-1-q)}")


def main():
    bt = bam_access.open_tumor()
    run("TUMOR", bt); bt.close()
    bn = bam_access.open_normal()
    run("NORMAL", bn); bn.close()


if __name__ == "__main__":
    main()