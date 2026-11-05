import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

bam = bam_access.open_tumor()
POS0 = 67282064 - 1

# 1) consensus of high-quality reads per position in +/-100bp
counts = collections.defaultdict(collections.Counter)
for col in bam.pileup("chr5", POS0 - 100, POS0 + 100, stepper="nofilter", truncate=False):
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_qualities[qpos] < 20:
            continue
        counts[col.reference_pos][aln.query_sequence[qpos]] += 1
consensus = {p: c.most_common(1)[0][0] for p, c in counts.items()}

# 2) per-alt-read shared-mismatch haplotype
alt_reads, ref_reads = [], []
for col in bam.pileup("chr5", POS0 - 100, POS0 + 100, stepper="nofilter", truncate=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        qpos = pr.query_position
        if qpos is None:
            continue
        is_alt = aln.query_sequence[qpos] == "T"
        # mismatches vs local consensus across the read span
        mism = []
        for dr in range(-100, 101):
            rp = POS0 + dr
            q = qpos + dr
            if 0 <= q < aln.query_length and rp in consensus:
                if aln.query_sequence[q] != consensus[rp] and aln.query_qualities[q] >= 20:
                    mism.append(f"{rp}:{aln.query_sequence[q]}>cons{consensus[rp]}")
        row = {"is_alt": is_alt, "n_shared_mism": len(mism), "mism": mism[:12],
               "start": aln.reference_start, "mapq": aln.mapping_quality,
               "strand": "-" if aln.is_reverse else "+"}
        (alt_reads if is_alt else ref_reads).append(row)

print("=== ALT READS (tumor) ===")
for r in alt_reads:
    print(json.dumps(r))
print("=== summary ===")
print("alt n_shared_mism:", [r["n_shared_mism"] for r in alt_reads])
print("ref n_shared_mism dist:", collections.Counter(r["n_shared_mism"] for r in ref_reads[0:0] if False) or "n/a")
# mismatch-profile overlap among alt reads
from itertools import combinations
for a, b in combinations(alt_reads, 2):
    sa, sb = set(a["mism"]), set(b["mism"])
    inter = len(sa & sb)
    print(f"pair overlap: {inter} shared mismatch positions")