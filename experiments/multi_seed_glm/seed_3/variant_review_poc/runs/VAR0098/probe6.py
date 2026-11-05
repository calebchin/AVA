"""probe6: direct base-count pileups at specific nearby positions in tumor and normal,
among primary non-dup reads with mapq>=40 vs all reads, split by position.
Positions of interest (absolute): 127619567, 127619571, 127619572, 127619620, 127619637,
plus the locus 127619598.
"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 127619598, "G", "A"
POS0 = POS - 1
SITES = [127619567, 127619571, 127619572, 127619598, 127619620, 127619637]


def base_at(read, p0):
    d = {}
    ref = read.reference_start
    q = 0
    for (op, ln) in read.cigartuples or ():
        if op in (0, 7, 8):
            for k in range(ln):
                d[ref + k] = (read.query_sequence[q + k], read.query_qualities[q + k])
            ref += ln; q += ln
        elif op in (1, 4):
            q += ln
        elif op in (2, 3):
            ref += ln
        else:
            q += ln; ref += ln
    return d.get(p0)


def collect(opener, p0):
    bf = opener()
    hi = collections.Counter()
    lo = collections.Counter()
    bqs = collections.defaultdict(list)
    for r in bf.fetch(CHROM, p0 - 1, p0 + 2):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or r.is_qcfail:
            continue
        b = base_at(r, p0)
        if b is None:
            lo["<no-align-base>"] += 0
            continue
        (base, bq) = b
        if r.mapping_quality >= 40:
            hi[base] += 1
            bqs[base].append(bq)
        else:
            lo[base] += 1
    bf.close()
    return {"mq_ge40": dict(hi), "mq_lt40": dict(lo), "bqs": {k: v for k, v in bqs.items()}}


def main():
    for lab, opener in (("tumor", open_tumor), ("normal", open_normal)):
        print("###", lab)
        for p in SITES:
            c = collect(opener, p - 1)
            print(f"  pos {p}: mq>=40 {c['mq_ge40']}  mq<40 {c['mq_lt40']}")


if __name__ == "__main__":
    main()