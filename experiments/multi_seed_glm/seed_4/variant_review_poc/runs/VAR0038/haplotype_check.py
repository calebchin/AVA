"""Follow-up: compare ALT-read vs REF-read haplotypes around chr8:112935314 G>A.

Questions:
  a) Which offsets do the ALT reads mismatch (vs the ref-read consensus)?
  b) Does the ALT haplotype look like the REF haplotype shifted by 1 (misaligned
     indel) or like a genuine 2bp adjacent substitution (TG->GA)?
  c) Do ref reads with NM>0 mismatch anywhere near the ALT-mismatch offsets?
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor

CHROM, POS = "chr8", 112935314
P0 = POS - 1
W = 40

tum = open_tumor()

# build ref-consensus from ref (G-carrying at locus) reads
base_at = collections.defaultdict(collections.Counter)
alt_reads, ref_reads = [], []

for read in tum.fetch(CHROM, P0 - W, POS + W):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    seq = read.query_sequence
    if seq is None:
        continue
    rec = {"name": read.query_name, "start": read.reference_start, "seq": seq,
           "cigar": read.cigarstring, "nm": None, "read_len": read.query_length}
    try:
        rec["nm"] = read.get_tag("NM")
    except KeyError:
        pass
    # locus base
    refpos = read.reference_start; qidx = 0; lb = None
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):
            if refpos <= P0 < refpos + l:
                lb = seq[qidx + (P0 - refpos)]
            refpos += l; qidx += l
        elif op == 1: qidx += l
        elif op == 2: refpos += l
        elif op == 4: qidx += l
        elif op == 3: refpos += l
    if lb is None:
        continue
    rec["locus_base"] = lb
    (alt_reads if lb == "A" else ref_reads).append(rec)
    refpos = read.reference_start; qidx = 0
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):
            lo, hi = refpos, refpos + l - 1
            a = max(P0 - W, lo); b = min(P0 + W, hi)
            if a <= b:
                qs = qidx + (a - lo)
                for i in range(b - a + 1):
                    base_at[a + i - P0][seq[qs + i]] += 1
            refpos += l; qidx += l
        elif op == 1:
            qidx += l
        elif op == 2:
            refpos += l
        elif op == 4:
            qidx += l
        elif op == 3:
            refpos += l

consensus = ""
for off in range(-W, W + 1):
    c = base_at[off]
    consensus += c.most_common(1)[0][0] if c else "."

print("REF-consensus (%+d..%+d, offset 0 marked):" % (-W, W))
print(consensus)
print(" " * W + "^")

# mismatch signatures of ALT reads vs consensus
alt_cigar = []
for read in tum.fetch(CHROM, P0 - W, POS + W):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    seq = read.query_sequence
    if seq is None:
        continue
    refpos = read.reference_start; qidx = 0; lb = None
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):
            if refpos <= P0 < refpos + l:
                lb = seq[qidx + (P0 - refpos)]
            refpos += l; qidx += l
        elif op == 1: qidx += l
        elif op == 2: refpos += l
        elif op == 4: qidx += l
        elif op == 3: refpos += l
    if lb is None:
        continue
    tag = read.get_tag("NM") if read.has_tag("NM") else None
    mism = []
    refpos = read.reference_start; qidx = 0
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):
            for i in range(l):
                rp = refpos + i; off = rp - P0
                if abs(off) <= W:
                    b = seq[qidx + i]; c = consensus[off + W]
                    if b != c and c != ".":
                        mism.append((off, b, c))
            refpos += l; qidx += l
        elif op == 1:
            if P0 - W <= refpos <= P0 + W:
                mism.append(("INS", refpos - P0, l))
            qidx += l
        elif op == 2:
            rrp = refpos
            while rrp < refpos + l:
                off = rrp - P0
                if abs(off) <= W:
                    mism.append(("DEL", off, 1))
                rrp += 1
            refpos += l
        elif op == 4:
            qidx += l
        elif op == 3:
            refpos += l
    entry = {"nm": tag, "n_mism_window": len(mism), "mismatch_offsets": mism}
    (alt_cigar if lb == "A" else []).append(entry)

summ = collections.Counter()
for e in alt_cigar:
    key = tuple(sorted((str(a) for a, b, c in e["mismatch_offsets"])))
    summ[(e["nm"], e["n_mism_window"], key)] += 1
print("\nALT reads mismatch-signature vs ref-consensus (NM, n_mism, offsets):")
for k, n in sorted(summ.items(), key=lambda x: -x[1]):
    print(f"  x{n}: NM={k[0]} n_mism={k[1]} offsets={k[2]}")

# same signature for REF reads
ref_sig = collections.Counter()
for read in tum.fetch(CHROM, P0 - W, POS + W):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    seq = read.query_sequence
    if seq is None:
        continue
    refpos = read.reference_start; qidx = 0; lb = None
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):
            if refpos <= P0 < refpos + l:
                lb = seq[qidx + (P0 - refpos)]
            refpos += l; qidx += l
        elif op == 1: qidx += l
        elif op == 2: refpos += l
        elif op == 4: qidx += l
        elif op == 3: refpos += l
    if lb is None or lb == "A":
        continue
    mism = []
    refpos = read.reference_start; qidx = 0
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):
            for i in range(l):
                off = refpos + i - P0
                if abs(off) <= W:
                    b = seq[qidx + i]; c = consensus[off + W]
                    if b != c and c != ".":
                        mism.append(off)
            refpos += l; qidx += l
        elif op == 1:
            if P0 - W <= refpos <= P0 + W:
                mism.append("INS@%d" % (refpos - P0))
            qidx += l
        elif op == 2:
            for i in range(l):
                off = refpos + i - P0
                if abs(off) <= W:
                    mism.append("DEL@%d" % off)
            refpos += l
        elif op == 4:
            qidx += l
        elif op == 3:
            refpos += l
    ref_sig[tuple(sorted(set(map(str, mism))))] += 1
print("\nREF reads mismatch-signature vs consensus:")
for k, n in sorted(ref_sig.items(), key=lambda x: -x[1])[:12]:
    print(f"  x{n}: {k}")

# print 3 alt-read and 3 ref-read window sequences for eyeball compare
print("\nSample ALT reads (window -20..+20 as aligned):")
for read in tum.fetch(CHROM, P0 - W, POS + W):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    seq = read.query_sequence
    refpos = read.reference_start; qidx = 0; lb = None
    for op, l in read.cigartuples or []:
        if op in (0, 7, 8):
            if refpos <= P0 < refpos + l:
                lb = seq[qidx + (P0 - refpos)]
            refpos += l; qidx += l
        elif op == 1: qidx += l
        elif op == 2: refpos += l
        elif op == 4: qidx += l
        elif op == 3: refpos += l
    if lb is None:
        continue
    s = ""
    for off in range(-20, 21):
        rp = P0 + off
        b = "."
        refpos = read.reference_start; qidx = 0
        for op, l in read.cigartuples or []:
            if op in (0, 7, 8):
                if refpos <= rp < refpos + l:
                    b = seq[qidx + (rp - refpos)]
                refpos += l; qidx += l
            elif op == 1: qidx += l
            elif op == 2: refpos += l
            elif op == 4: qidx += l
            elif op == 3: refpos += l
        s += b
    tag = read.get_tag("NM") if read.has_tag("NM") else "?"
    grp = "ALT" if lb == "A" else "ref"
    print(f"  {grp} {read.query_name[:14]:14s} NM={tag:>2s} start={read.reference_start} {s}")