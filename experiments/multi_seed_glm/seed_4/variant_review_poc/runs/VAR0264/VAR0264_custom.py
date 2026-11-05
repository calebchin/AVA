import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, collections

chrom, pos, ref, alt = "chr12", 53949, "G", "A"  # 1-based
p0 = pos - 1

def scan(fh, label):
    nm_alt, nm_ref = [], []
    other = collections.Counter()
    for r in fh.fetch(chrom, p0, p0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None or r.reference_start is None:
            continue
        refpos = r.get_reference_positions(full_length=True)
        idx = None
        for i, rp in enumerate(refpos):
            if rp == p0:
                idx = i
                break
        if idx is None:
            continue
        base = seq[idx]
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        (nm_alt if base == alt else nm_ref if base == ref else None and other).__class__
        if base == alt:
            nm_alt.append(nm)
        elif base == ref:
            nm_ref.append(nm)
        else:
            other[base] += 1
            if nm is not None:
                nm_ref.append(nm)
    print(label, "altN=%d other=%s" % (len(nm_alt), dict(other)))
    print("  NM dist alt:", collections.Counter(nm_alt))
    print("  NM dist ref+other:", collections.Counter(nm_ref))

scan(open_tumor(), "TUMOR")
scan(open_normal(), "NORMAL")

# local context: consensus around site from tumor refs (context of mismatch-prone seq)
fh = open_tumor()
ctx = collections.Counter()
for r in fh.fetch(chrom, p0 - 3, p0 + 4):
    if r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    refpos = r.get_reference_positions(full_length=True)
    try:
        i = refpos.index(p0)
    except ValueError:
        continue
    lo = max(0, i - 3)
    ctx[seq[lo:i + 4]] += 1
print("local 7bp context top:", ctx.most_common(5))