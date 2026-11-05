#!/usr/bin/env python
"""VAR0115 custom read-level views (modified copy of shared extractor ideas).

Changes vs shared script: I add (a) MAPQ-stratified ref/alt counts,
(b) per-read position of the variant base in the read (cycle) and position of
*other* mismatches, (c) mate-pair agreement among overlapping read pairs,
(d) read1/read2 breakdown, (e) local sequence context windows from the reads,
(f) strand-split alt counts, and (g) normal alt-read detail.
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr19", 55767455, "T", "A"
P0 = POS - 1  # 0-based

def mismatch_positions(read, ref_seq_at):
    """Return list of (ref_pos0, read_cycle_len) differences vs reference."""
    pos = read.reference_start
    out = []
    rpos = 0
    ref_iter = iter(read.query_sequence)
    qi = 0
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):  # M/=/X
            for i in range(l):
                rp = pos + i
                b = read.query_sequence[qi + i]
                if ref_seq_at(rp, b) and b.upper() != REF.upper():
                    pass
                if ref_seq_at(rp, b):
                    out.append((rp, qi + i))
            pos += l; qi += l
        elif op == 1:  # I
            qi += l
            out.append((pos, -1))
        elif op == 2 or op == 3:  # D/N
            pos += l
        elif op == 4:  # S
            qi += l
        elif op == 5 or op == 6:  # H/P
            pass
    return out

def main():
    for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
        bam = opener()
        reads = list(bam.fetch(CHROM, P0 - 1, P0 + 1))
        # build a tiny reference around the site from the pileup consensus
        # (use base with highest count per position among MAPQ>=30, BQ>=30 reads over a +-100 window)
        W = 120
        win = bam.pileup(CHROM, P0 - W, P0 + W, stepper="all",
                         min_base_quality=25, ignore_overlaps=False)
        refmap = {}
        for col in win:
            rpos0 = col.reference_pos
            counts = collections.Counter()
            for pr in col.pileups:
                aln = pr.alignment
                if aln.mapping_quality < 30 or aln.is_secondary or aln.is_supplementary:
                    continue
                b = aln.query_sequence[pr.query_position]
                counts[b] += 1
            if counts:
                refmap[rpos0] = counts.most_common(1)[0][0]

        def ref_at(rpos, b):
            return rpos in refmap

        print(f"===== {name} =====")
        print("reads fetched:", len(reads))
        strat = collections.defaultdict(lambda: [0, 0])  # mapq_bin -> [n, alt]
        r1_r2 = collections.defaultdict(lambda: [0, 0])
        mism_all = collections.Counter()  # per-read mismatch counts (excluding deletions near site)
        frag = {}
        alt_by_cycle = []
        other_mism_of_alt = []
        ref_mism_counts = collections.Counter()
        alt_mism_counts = collections.Counter()
        frags_detail = {}
        for r in reads:
            if r.is_secondary or r.is_supplementary:
                continue
            mq = r.mapping_quality
            b_here = None
            # find base at P0
            for op, l in r.cigartuples or []:
                if op == 4 or op == 5:
                    if op == 5: continue
                    break
            seqpos = None
            # recompute query offset at P0
            offset = 0
            refpos = r.reference_start
            qoff = 0
            for op, l in (r.cigartuples or []):
                if op in (0, 7, 8):
                    if refpos <= P0 < refpos + l:
                        seqpos = qoff + (P0 - refpos)
                    refpos += l; qoff += l
                elif op in (2, 3):
                    if op == 2 and refpos <= P0 < refpos + l:
                        seqpos = None
                    refpos += l
                elif op == 1:
                    qoff += l
                elif op == 4:
                    qoff += l
                elif op in (5, 6):
                    pass
            if seqpos is not None:
                b_here = r.query_sequence[seqpos]
                bq = r.query_qualities[seqpos] if r.query_qualities is not None else None
                readlen = len(r.query_sequence)
                # distance to nearest end (query coords)
                dist_l = seqpos; dist_r = readlen - 1 - seqpos
                cycle_frac = seqpos / readlen
            else:
                b_here, bq, cycle_frac, dist_l = None, None, None, None
                dist_r = None
            bin_ = "MQ0" if mq == 0 else ("low<20" if mq < 20 else "mid20-29" if mq < 30 else "high>=30")
            is_alt = b_here == ALT
            strat[bin_][0] += 1
            if is_alt: strat[bin_][1] += 1
            rg = "R1" if r.is_read1 else ("R2" if r.is_read2 else "?")
            r1_r2[(rg, b_here == ALT if b_here else None)][0] += 1
            if b_here is not None:
                if b_here == ALT:
                    r1_r2[(rg, True)][1] += 1
                    alt_by_cycle.append((round(cycle_frac, 2), dist_l, dist_r, bq, mq))
            # mismatches vs refmap
            if b_here is not None:
                mm = []
                for op, l in (r.cigartuples or []):
                    pass
                # count M-block mismatches
                refpos = r.reference_start; qoff = 0
                nmm = 0
                for op, l in (r.cigartuples or []):
                    if op in (0, 7, 8):
                        for i in range(l):
                            rp = refpos + i
                            if rp in refmap:
                                rb = refmap[rp]
                                qb = r.query_sequence[qoff + i]
                                if qb and qb.upper() != rb.upper() and rp != P0:
                                    nmm += 1
                        refpos += l; qoff += l
                    elif op == 1:
                        nmm += 2; qoff += l
                    elif op in (2, 3):
                        refpos += l
                    elif op == 4:
                        qoff += l
                if is_alt:
                    alt_mism_counts[nmm] += 1
                    # positions of other mismatches
                    oth = []
                    refpos = r.reference_start; qoff = 0
                    for op, l in (r.cigartuples or []):
                        if op in (0, 7, 8):
                            for i in range(l):
                                rp = refpos + i
                                if rp in refmap and rp != P0:
                                    rb = refmap[rp]
                                    qb = r.query_sequence[qoff + i]
                                    if qb and qb.upper() != rb.upper():
                                        oth.append(round((rp - P0) / 10.0) * 10)
                            refpos += l; qoff += l
                        elif op == 1:
                            qoff += l; oth.append("INS")
                        elif op in (2, 3):
                            refpos += l
                        elif op == 4:
                            qoff += l
                    other_mism_of_alt.append(sorted(set(map(str, oth))))
                else:
                    ref_mism_counts[nmm] += 1
        print("MAPQ-stratified (n_reads, n_alt):", dict(strat))
        print("R1/R2 x is_alt -> [n, n_alt]:", {str(k): v for k, v in r1_r2.items()})
        print("ref-read other-mismatch count histogram:", dict(sorted(ref_mism_counts.items())))
        print("alt-read other-mismatch count histogram:", dict(sorted(alt_mism_counts.items())))
        print("alt base read-position (cycle_frac, dist_left, dist_right, bq, mq):")
        for x in alt_by_cycle:
            print("   ", x)
        print("alt reads: other-mismatch dist-from-variant(bp):", other_mism_of_alt)
        # read-level positions of alt reads: do mate pairs agree?
        pairs = collections.defaultdict(list)
        for r in reads:
            if r.is_secondary or r.is_supplementary: continue
            pairs[r.query_name].append(r)
        agree = disagree = single = 0
        for name2, rs in pairs.items():
            if len(rs) == 2:
                bs = set()
                for r in rs:
                    refpos = r.reference_start; qoff = 0
                    for op, l in (r.cigartuples or []):
                        if op in (0, 7, 8):
                            if refpos <= P0 < refpos + l:
                                bs.add(r.query_sequence[qoff + (P0 - refpos)])
                            refpos += l; qoff += l
                        elif op in (1, 4):
                            qoff += l
                        elif op in (2, 3):
                            refpos += l
                if ALT in bs and bs <= {ALT}:
                    agree += 1
                elif len(bs) > 1:
                    disagree += 1
                else:
                    single += 1
            else:
                single += 1
        print(f"fragments: both-mates-alt(consistent)={agree} mate-disagreement={disagree} single/one-mate-alt={single}")
        bam.close()

if __name__ == "__main__":
    main()