import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS0 = "chr10", 37507930 - 1
REF, ALT = "C", "T"
W = 30  # window either side

tf = open_tumor()
nf = open_normal()

def mismatch_profile(sam, label):
    mism = []   # (offset from locus, ref->alt) for alt-support reads AND all reads
    allmm = collections.Counter()
    for r in sam.fetch(CHROM, POS0 - 200, POS0 + 200):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        if not (r.reference_start <= POS0 < r.reference_end or 0):
            pass
        # find read base at locus
        seq, quals = r.query_sequence, r.query_qualities
        for qp, rp in r.get_aligned_pairs(matches_only=False):
            if rp is not None and qp is not None and rp == POS0:
                b = seq[qp]
                if b is None: continue
                allmm[(rp, r.reference_start)] = b
        # count mismatches per read (aligned to ref via MD tag when available)
        tags = dict(r.tags) if r.tags else {}
        md = tags.get("MD")
        mism.append((r.reference_start, r.is_reverse, tags.get("NM", None), md, b if (qp is not None and rp == POS0) else None))
    return mism

# simpler: per-read table around locus for tumor reads whose base at locus is not C
mm = collections.Counter()
altrows = []
for r in tf.fetch(CHROM, POS0-5, POS0+5):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    seq, q = r.query_sequence, r.query_qualities
    pairs = [p for p in r.get_aligned_pairs(matches_only=True)]
    base_at = {}
    for qp, rp in pairs:
        base_at[rp] = (seq[qp], q[qp])
    if POS0 not in base_at:
        continue
    b, bq = base_at[POS0]
    if b == ALT:
        # look at neighboring mismatches within window in the same read
        tags = dict(r.tags) if r.tags else {}
        md = tags.get("MD", "")
        altrows.append(dict(start=r.reference_start, end=r.reference_end, fwd=(not r.is_reverse),
                            bq_at=bq, nm=tags.get("NM"), md=md,
                            len=len(seq)))
        # neighbors: positions +-10 with non-ref base relative to MD
    mm[b] += 1
print("tumor base counts at locus:", dict(mm), "alt rows:", len(altrows))
for a in altrows:
    print(a)

# damage/context check: for ALL tumor reads, count C>T mismatches at locus-near positions is not derivable without reference.
# Instead: use MD tags of alt-support reads to list their mismatch positions relative to locus.
print("\n--- normal ---")
mmn = collections.Counter()
for r in nf.fetch(CHROM, POS0-5, POS0+5):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            mmn[seq[qp]] += 1
print("normal base counts at locus:", dict(mmn))

# neighbor purity: how noisy is this locus in tumor vs typical positions nearby (error-rate baseline)
def neighbor_purity(sam, label):
    out = {}
    for p in range(POS0-6, POS0+7):
        c = collections.Counter()
        for r in sam.fetch(CHROM, p, p+1):
            if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary: continue
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if rp == p:
                    c[r.query_sequence[qp]] += 1
        tot = sum(v for k, v in c.items())
        maj = c.most_common(1)[0][1] if c else 0
        out[p-POS0] = (tot, maj/tot if tot else 0, dict(c.most_common(4)))
    return out
print("\ntumor neighbor purity (offset: tot, frac_consensus, counts):")
for k, v in neighbor_purity(tf, "tumor").items():
    print(k, v)
print("\nnormal neighbor purity:")
for k, v in neighbor_purity(nf, "normal").items():
    print(k, v)
