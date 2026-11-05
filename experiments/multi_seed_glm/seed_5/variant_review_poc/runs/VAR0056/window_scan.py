"""Custom window scan for VAR0056 (my copy; NOT the shared script).

1) Scans the +/-10bp window around chr12:55114997 for any position where the
   pileup deviates from consensus, to rule out a coordinate offset or a
   neighboring somatic spike.
2) Reports exact-site base counts incl. strand for TUMOR and NORMAL.
"""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bam_access

CHROM, POS1 = "chr12", 55114997
WINDOW = 10
pos0 = POS1 - 1

def scan(bam, label):
    print(f"=== {label} window chr12:{pos0-WINDOW+1}-{pos0+WINDOW+1} ===")
    data = {}
    for col in bam.pileup(CHROM, pos0 - WINDOW, pos0 + WINDOW + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos
        c = collections.Counter()
        fr = [0, 0]
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else -1
            c[b] += 1
            if bq >= 20:
                fr[1] += 1 if aln.is_reverse else 0
                fr[0] += 0 if aln.is_reverse else 1
        data[p + 1] = (c, fr)
    for p in sorted(data):
        c, fr = data[p]
        tot = sum(c.values())
        if not tot:
            continue
        cons, cn = c.most_common(1)[0]
        items = " ".join(f"{b}={n}" for b, n in sorted(c.items()))
        mark = "  <-- CANDIDATE SITE" if p == POS1 else ""
        deviant = "  DEVIANT" if tot >= 10 and cn < 0.85 * tot else ""
        print(f"  pos{p}: depth={tot} [{items}] cons={cons} f/r(bq>=20)={fr[0]}/{fr[1]}{deviant}{mark}")
    bam.close()

bam = bam_access.open_tumor(); scan(bam, "TUMOR")
bam = bam_access.open_normal(); scan(bam, "NORMAL")