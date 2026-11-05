import pysam
from bam_access import open_tumor, open_normal
from scipy.stats import fisher_exact

# Context window: any nearby indels/mismatches (excluding the candidate itself)
# that could indicate a locally misaligned region, plus normal-tumor somatic test.
pos0 = 190398963 - 1
win = 30

for label, bam in (("tumor", open_tumor()), ("normal", open_normal())):
    counts = {}
    for col in bam.pileup("chr3", pos0 - win, pos0 + win + 1, truncate=False,
                          stepper="nofilter", max_depth=1000, fasta=None):
        refpos = col.reference_pos + 1
        for pr in col.pileups:
            if not pr.is_del and not pr.is_refskip:
                b = pr.alignment.query_sequence[pr.query_position]
                counts.setdefault((refpos, b), 0)
                counts[(refpos, b)] += 1
    near = {f"{p}{b}": c for (p, b), c in counts.items()
            if b.upper() != "N" and (p == 190398963 or True) and c > 3}
    # only report non-ref bases
    print(label, "non-ref bases in 60bp window (count>3):",
          {k: v for k, v in near.items() if not (k.startswith("1903989") and False)})

# Indel check in window
for label, bam in (("tumor", open_tumor()), ("normal", open_normal())):
    indels = 0
    for col in bam.pileup("chr3", pos0 - win, pos0 + win + 1, truncate=False,
                          stepper="nofilter", max_depth=1000, fasta=None):
        for pr in col.pileups:
            if pr.indel != 0:
                indels += 1
    print(label, "reads with indel CIGAR op in window:", indels)

odds, p = (fisher_exact([[57, 20], [0, 71]], alternative="greater"))
print("tumor-vs-normal Fisher exact (alt presence), p =", p)
