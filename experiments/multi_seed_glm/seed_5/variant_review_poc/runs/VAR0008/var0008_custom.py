import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, collections

chrom, pos0, ref, alt = "chr5", 132982237 - 1, "A", "G"

def scan(name, fh):
    fwd_alt = 0; rev_alt = 0
    rows = []
    for read in fh.fetch(chrom, pos0, pos0 + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        rp = read.get_aligned_pairs(matches_only=True)
        b_at = None; qual_at = None; cycle_from_start = None; cycle_from_end = None
        for qpos, rpos in rp:
            if rpos == pos0 and qpos is not None:
                b_at = seq[qpos]; qual_at = qual[qpos]
                cycle_from_start = qpos
                cycle_from_end = len(seq) - 1 - qpos
        base = b_at
        if base == alt:
            if read.is_reverse: rev_alt += 1
            else: fwd_alt += 1
            rows.append(dict(start=read.reference_start, strand="-" if read.is_reverse else "+",
                             bq=qual_at, cs=cycle_from_start, ce=cycle_from_end,
                             readlen=len(seq), nm=read.get_tag("NM") if read.has_tag("NM") else None,
                             mq=read.mapping_quality))
        elif base == ref:
            pass
    counts = collections.Counter()
    n_reads = 0
    for read in fh.fetch(chrom, pos0, pos0 + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped: continue
        n_reads += 1
        rp = read.get_aligned_pairs(matches_only=True)
        for qpos, rpos in rp:
            if rpos == pos0:
                counts[read.query_sequence[qpos]] += 1
    print(f"== {name}: base counts {dict(counts)} (of {n_reads} non-dup reads); alt fwd={fwd_alt} rev={rev_alt}")
    for r in rows:
        print(f"   alt read: {r}")

with open_tumor() as t:
    scan("TUMOR", t)
with open_normal() as n:
    scan("NORMAL", n)

# Neighbor context: count low-quality ('-' strand) A>G misreads at a few nearby positions in normal
def neighbor_noise(fh, name):
    hits = 0
    for p in range(pos0 - 20, pos0 + 21):
        if p == pos0: continue
        for read in fh.fetch(chrom, p, p + 1):
            if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped: continue
            if not read.is_reverse: continue
            rp = read.get_aligned_pairs(matches_only=True)
            for qpos, rpos in rp:
                if rpos == p and read.query_sequence[qpos] == "G" and read.query_qualities[qpos] < 15 and "A" != "G":
                    refq = [(read.query_sequence[q2], read.query_qualities[q2]) for q2, r2 in rp if r2 == p]
                    hits += 1
                    break
    print(f"{name}: reverse-strand low-BQ(<15) G-supports at other positions in +/-20bp window (vs ref-any): {hits}")
with open_normal() as n:
    neighbor_noise(n, "NORMAL")
with open_tumor() as t:
    neighbor_noise(t, "TUMOR")
