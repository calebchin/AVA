"""Custom deep-dive for VAR0063 chr11:1873867 A>G.

Modified-from-shared extractor: instead of summary features only, dump each read
overlapping the locus with full alignment anatomy (CIGAR, read length, whether the
variant falls on the terminal cycle, mate overlap, duplicate status) plus a
neighborhood mismatch profile (bases + qualities around the variant within the read).
Answers: is the alt supported by independent molecules, or by a single fragment /
read-end overlap?
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pysam
from VAR0063_bam_access import open_tumor, open_normal

CHROM, POS1, REF, ALT = "chr11", 1873867, "A", "G"
POS0 = POS1 - 1  # 0-based


def reads_overlapping(bam):
    for r in bam.fetch(CHROM, POS0, POS0 + 1):
        yield r


def describe(read):
    # find query position aligned to POS0
    qpos = read.get_reference_positions()
    qi = None
    for i, rp in enumerate(qpos):
        if rp == POS0:
            qi = i
            break
    seq, bq = read.query_sequence, read.query_qualities
    base = bq_v = None
    if qi is not None:
        base = seq[qi]
        bq_v = bq[qi]
    # context around the variant inside the read
    lo, hi = max(0, qi - 6), min(len(seq), qi + 7) if qi is not None else (None, None)
    ctx = seq[lo:hi] if qi is not None else ""
    ctxq = ",".join(str(x) for x in bq[lo:hi]) if qi is not None else ""
    # ref_end_dist
    end_dist = min(qi, len(seq) - 1 - qi) if qi is not None else None
    mate_ok = read.is_paired and not read.mate_is_unmapped
    return {
        "name": read.query_name, "flag": read.flag, "strand": "-" if read.is_reverse else "+",
        "mapq": read.mapping_quality, "cigar": read.cigarstring,
        "readlen_aln": len(qpos),
        "readlen_query": len(seq),
        "ref_start0": read.reference_start,
        "ref_end0": read.reference_end,
        "base": base, "bq": bq_v,
        "end_dist": end_dist,  # distance from variant base to nearest aligned end
        "nm": read.get_tag("NM") if read.has_tag("NM") else None,
        "ctx": ctx, "ctx_q": ctxq,
        "mate_pos0": read.next_reference_start if mate_ok else None,
        "mate_rev": (read.mate_is_reverse if mate_ok else None),
        "dup": read.is_duplicate, "sec": read.is_secondary, "supp": read.is_supplementary,
        "mq0": read.mapping_quality == 0,
    }


for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    print(f"===== {label} chr11:{POS1} {REF}>{ALT} =====")
    rows = [describe(r) for r in reads_overlapping(opener())]
    rows.sort(key=lambda d: (d["ref_start0"], d["name"]))
    for d in rows:
        print(
            f"{d['name']} flag={d['flag']} {d['strand']} MQ={d['mapq']} cigar={d['cigar']} "
            f"span={d['ref_start0']}-{d['ref_end0']} base={d['base']} BQ={d['bq']} "
            f"enddist={d['end_dist']} NM={d['nm']} dup={d['dup']} sec={d['sec']} supp={d['supp']} "
            f"mate@{d['mate_pos0']} mateRev={d['mate_rev']} ctx={d['ctx']} q=[{d['ctx_q']}]"
        )
    # alt-read fragment groupings by mate pair
    alts = [d for d in rows if d["base"] == ALT]
    print(f"alt reads: {len(alts)}; distinct (start,mate_pos) pairs: "
          f"{sorted({(d['ref_start0'], d['mate_pos0'], d['strand']) for d in alts})}")