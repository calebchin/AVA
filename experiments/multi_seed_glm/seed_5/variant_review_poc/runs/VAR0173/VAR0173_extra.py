import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 131853140, "G", "T"  # 0-based POS

def load(handle):
    reads = []
    for r in handle.fetch(CHROM, POS - 200, POS + 200):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.reference_start <= POS < r.reference_end:
            reads.append(r)
    return reads

tum = load(open_tumor())
nor = load(open_normal())

def nm_dist(reads):
    return dict(collections.Counter(int(r.get_tag("NM")) if r.has_tag("NM") else -1 for r in reads))

print("TUMOR covering reads:", len(tum), "NM dist:", nm_dist(tum))
print("NORMAL covering reads:", len(nor), "NM dist:", nm_dist(nor))

# Alt reads in tumor: full mismatch profile
print("\n--- TUMOR ALT reads ---")
for r in tum:
    if r.query_sequence is None:
        continue
    offs = r.get_reference_positions(full_length=True)
    b = offs.index(POS) if POS in offs else None
    if b is None:
        continue
    base = r.query_sequence[b]
    if base != ALT and base != REF:
        print("other base", base, r.query_name)
    if base != ALT:
        continue
    q = r.query_qualities[b]
    mism = []
    for i, rp in enumerate(offs):
        if rp is None or rp == POS:
            continue
        rb = r.query_sequence[i]
        # reference base from reference sequence via get_reference_sequence not avail; use consensus of pileup instead
        mism.append((rp, rb, q))
    print(f"{r.query_name} strand={'+' if not r.is_reverse else '-'} start={r.reference_start+1} bq={q} mapq={r.mapping_quality} NM={r.get_tag('NM')} end_dist_left={b} end_dist_right={len(offs)-b-1}")
    print("   non-ref-base positions (excl. site):", [m for m in mism if m[1] not in "ACGTN"] or "none-hard-call", "count:", len([1 for m in mism]))

# Base at site in ALL tumor reads and normal reads (counts)
def count_bases(reads):
    c = collections.Counter()
    for r in reads:
        offs = r.get_reference_positions(full_length=True)
        if POS in offs:
            c[r.query_sequence[offs.index(POS)]] += 1
    return c

print("\nTumor base counts:", count_bases(tum))
print("Normal base counts:", count_bases(nor))

# Local reference context: infer from most common base at each nearby position (consensus)
def consensus(reads, lo, hi):
    row = []
    for p in range(lo, hi):
        c = collections.Counter()
        for r in reads:
            offs = r.get_reference_positions(full_length=True)
            if p in offs:
                c[r.query_sequence[offs.index(p)]] += 1
        row.append(c.most_common(1)[0][0] if c else "N")
    return "".join(row)

ctx = consensus(tum, POS - 10, POS + 11)
print("\nLocal consensus (-10..+10), site base marked with [*]:")
print(ctx[:10] + "[" + ctx[10] + "]" + ctx[11:])

# Alt read fragment starts / pairs
print("\n--- Alt read pairing ---")
for r in tum:
    offs = r.get_reference_positions(full_length=True)
    if POS in offs and r.query_sequence[offs.index(POS)] == ALT:
        print(r.query_name, "start", r.reference_start + 1, "mate_start", (r.next_reference_start + 1) if r.next_reference_start >= 0 else None, "tlen", r.template_length)