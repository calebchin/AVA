"""Mismatch positions, mates, and background mismatch profile for VAR0106."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 26144683
POS0 = POS - 1

t = open_tumor()
n = open_normal()

# reference base at each position near the site inferred from consensus of high-MQ reads
def ref_consensus(bam, start0, end0):
    seq = []
    for p in bam.pileup(CHROM, start0, end0, truncate=False, min_base_quality=20, min_mapping_quality=20):
        c = collections.Counter()
        for pr in p.pileups:
            if not pr.is_del and not pr.is_refskip:
                c[pr.alignment.query_sequence[pr.query_position]] += 1
        if c:
            seq.append((p.reference_pos + 1, c.most_common(1)[0][0]))
    return dict(seq)

ref = ref_consensus(t, POS0 - 40, POS0 + 41)
print("reference consensus (consensus of reads, tumor):")
print("".join(ref.get(p, "?") for p in sorted(ref)))

def mismatch_positions(read, ref):
    out = []
    for qp, rp in read.get_aligned_pairs():
        if qp is None or rp is None:
            continue
        b = read.query_sequence[qp]
        r = ref.get(rp + 1)
        if r and b != r:
            out.append((rp + 1, b, r, qp, read.query_qualities[qp]))
    return out

ALT_NAMES = set()
print("\n=== TUMOR alt reads, mismatch profile ===")
reads = [r for r in t.fetch(CHROM, POS0 - 1, POS0 + 2) if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
for r in reads:
    qpos = None
    for qp, rp in r.get_aligned_pairs():
        if rp == POS0:
            qpos = qp
            break
    if qpos is None or not r.query_sequence or r.query_sequence[qpos] != "G":
        continue
    ALT_NAMES.add(r.query_name)
    mm = mismatch_positions(r, ref)
    print("read", r.query_name, "start1", r.reference_start + 1, "len", r.query_length,
          "MQ", r.mapping_quality, "NM", r.get_tag("NM") if r.has_tag("NM") else "?",
          "rev", r.is_reverse)
    print("   mismatches (pos, base, ref, qpos, BQ):", mm)
    print("   dist of each mismatch to nearest read end:",
          [(min(qp, r.query_length - 1 - qp)) for _,_,_,qp,_ in mm])
    if r.mate_is_unmapped:
        print("   mate unmapped")
    elif r.next_reference_start:
        print("   mate at", r.next_reference_name, r.next_reference_start + 1,
              "same chrom:", r.next_reference_name == r.reference_name)

print("\n=== background mismatch positions (ref reads, tumor) ===")
bg = collections.Counter()
per_read = collections.Counter()
nreads = 0
for r in reads:
    if r.query_name in ALT_NAMES:
        continue
    nreads += 1
    mm = mismatch_positions(r, ref)
    per_read[len(mm)] += 1
    for pos, b, rr, qp, bq in mm:
        bg[(pos, b, rr)] += 1
        # distance of that mismatch to nearest read end
print("reads counted:", nreads, "mismatches per read:", dict(sorted(per_read.items())))
print("top background mismatch sites:", bg.most_common(10))

print("\n=== NORMAL: any G at site? any alt-like noise ===")
nreads_n = [r for r in n.fetch(CHROM, POS0 - 1, POS0 + 2) if not (r.is_unmapped or r.is_secondary or r.is_supplementary)]
g = 0
for r in nreads_n:
    qpos = None
    for qp, rp in r.get_aligned_pairs():
        if rp == POS0:
            qpos = qp
            break
    if qpos is not None and r.query_sequence and r.query_sequence[qpos] == "G":
        g += 1
print("normal reads overlapping:", len(nreads_n), "G-supporting:", g)