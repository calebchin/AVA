import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 115405496
P0 = POS - 1
CHROM = "chr10"
ALT = "T"

tb = open_tumor()
nb = open_normal()

def qpos_of(r, p0):
    off = r.get_reference_positions(full_length=False)
    if isinstance(off, list):
        for k, v in enumerate(off):
            if v == p0:
                return k
    return None

def probe(bam, label):
    print(f"==== {label} ====")
    for r in bam.fetch(CHROM, P0, P0 + 1):
        if r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None:
            continue
        qpos = qpos_of(r, P0)
        if qpos is None:
            continue
        base = seq[qpos]
        bq = qual[qpos] if qual is not None else None
        tag = "+" if not r.is_reverse else "-"
        if base == ALT:
            end_dist = min(qpos, len(seq) - 1 - qpos)
            rev = seq[::-1]  # for reverse reads, qpos from left
            print(f"qname={r.query_name} flag={r.flag} read1={r.is_read1} read2={r.is_read2} strand={tag} "
                  f"start={r.reference_start} end={r.reference_end} mate_start={r.next_reference_start} "
                  f"tlen={r.template_length} proper={r.is_proper_pair} readlen={len(seq)} qpos={qpos} "
                  f"bq={bq} end_dist={end_dist} nm={r.get_tag('NM') if r.has_tag('NM') else '-'} cigar={r.cigarstring}")

print("TUMOR alt reads:")
probe(tb, "TUMOR")
print("NORMAL alt reads:")
probe(nb, "NORMAL")

# qname grouping
print("=== grouping alt reads by qname (tumor) ===")
groups = {}
for r in tb.fetch(CHROM, P0, P0 + 1):
    if r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    if seq is None:
        continue
    qpos = qpos_of(r, P0)
    if qpos is None:
        continue
    if seq[qpos] == ALT:
        qn = r.query_name
        rec = {"strand": "+" if not r.is_reverse else "-", "start": r.reference_start,
               "bq": r.query_qualities[qpos] if r.query_qualities else None,
               "read1": r.is_read1, "read2": r.is_read2}
        groups.setdefault(qn, []).append(rec)
print(groups)

# neighborhood pileup at tumor and normal
print("=== neighborhood base counts (tumor | normal), chr10 pos window ===")
for label, bam in (("T", tb), ("N", nb)):
    print(f"-- {label} --")
    for dp in range(-5, 6):
        pos = P0 + dp
        counts = {}
        total = 0
        for r in bam.fetch(CHROM, pos, pos + 1):
            if r.is_secondary or r.is_supplementary:
                continue
            seq = r.query_sequence
            if seq is None:
                continue
            qpos = qpos_of(r, pos)
            if qpos is None:
                continue
            b = seq[qpos]
            counts[b] = counts.get(b, 0) + 1
            total += 1
        print(f"  chr10:{pos+1}: total={total} {dict(sorted(counts.items()))}")

# check for nearby mismatches on the alt reads (pattern of errors consistent with misalignment)
print("=== per-alt-read mismatch list (tumor) ===")
for r in tb.fetch(CHROM, P0, P0 + 1):
    if r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    if seq is None:
        continue
    qpos = qpos_of(r, P0)
    if qpos is None or seq[qpos] != ALT:
        continue
    off = r.get_reference_positions(full_length=False)
    mis = []
    for k, refp in enumerate(off):
        if refp is None:
            continue
        b = seq[k]
        # ref base unknown w/o fasta; just count matches by comparing with md? use NM tag + positions of adjacent mismatches flagged via qual
        pass
    print(f"  {r.query_name}: cigar={r.cigarstring} NM={r.get_tag('NM') if r.has_tag('NM') else '-'} "
          f"quals={list(r.query_qualities) if r.query_qualities else None}")