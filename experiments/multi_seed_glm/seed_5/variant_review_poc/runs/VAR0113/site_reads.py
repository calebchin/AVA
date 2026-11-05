"""List every primary read covering chr2:44942471 with start, strand, base at site,
5'/3' offsets, plus normal-site reads; and check read-start distribution."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 44942471, "G", "A"
pos0 = POS - 1

def site_reads(fh):
    rows = []
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        base = bqual = qidx = None
        rp, qoff = r.reference_start, 0
        for qop, qlen in r.cigartuples:
            if qop == 0:
                if rp <= pos0 < rp + qlen:
                    qidx = qoff + (pos0 - rp)
                    base = r.query_sequence[qidx]
                    bqual = r.query_qualities[qidx]
                    break
                rp += qlen
                qoff += qlen
        if base is None:
            base = bqual = None
            continue
        rows.append((r.reference_start + 1, "-" if r.is_reverse else "+", base, bqual,
                     qidx + 1, r.query_length - qidx, r.query_name[:28], r.cigarstring, r.mapping_quality))
    return rows

t = site_reads(open_tumor())
n = site_reads(open_normal())
print("== TUMOR site reads (start, strand, base, BQ, 5'offset, 3'dist, name, cigar, MQ) ==")
for row in sorted(t):
    print(row)
print("counts:", len(t), "alt:", sum(1 for x in t if x[2] == ALT))
print()
print("== NORMAL site reads ==")
for row in sorted(n):
    print(row)
print("counts:", len(n), "alt:", sum(1 for x in n if x[2] == ALT))