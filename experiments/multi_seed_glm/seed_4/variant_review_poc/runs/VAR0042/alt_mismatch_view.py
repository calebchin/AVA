import sys, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS = 'chr8', 134551401
POS0 = POS - 1

# Build a reference window by taking the consensus of high-NM-0 reads
def ref_window(fh, w=200):
    counts = {}
    for r in fh.fetch(CHROM, POS0 - w, POS0 + w):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        p, idx = r.reference_start, 0
        for op, ln in r.cigartuples or []:
            if op in (0, 7, 8):
                for k in range(ln):
                    refpos = p + k
                    counts.setdefault(refpos, collections.Counter())[seq[idx + k]] += 1
                p += ln; idx += ln
            elif op == 1:
                idx += ln
            elif op == 2:
                p += ln
            elif op == 4:
                idx += ln
            elif op == 3:
                p += ln
    return {pos: c.most_common(1)[0][0] for pos, c in counts.items() if len(c)}

fh = open_tumor()
window = ref_window(fh)
start, end = min(window) - 20, max(window) + 20
refseq = ''.join(window.get(p, '.') for p in range(start, end))

mismatch_slots = collections.Counter()
mismatch_pairs = collections.Counter()
read_len = collections.Counter()
alt_positions_per_read = []

for r in fh.fetch(CHROM, POS0 - 200, POS0 + 200):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    seq = r.query_sequence
    qual = r.query_qualities
    p, idx = r.reference_start, 0
    is_alt = False
    mm = []
    for op, ln in r.cigartuples or []:
        if op in (0, 7, 8):
            for k in range(ln):
                refpos = p + k
                qb = seq[idx + k]
                expected = window.get(refpos)
                if expected is not None and qb != expected:
                    if qual and qual[idx + k] < 25:
                        continue
                    mm.append((refpos - POS0, expected, qb))
                    if qb == 'A' and refpos == POS0:
                        is_alt = True
            p += ln; idx += ln
        elif op == 1:
            idx += ln
        elif op == 2:
            p += ln
        elif op == 4:
            idx += ln
        elif op == 3:
            p += ln
    if not mm:
        continue
    slots = tuple(sorted(m[0] for m in mm))
    letters = ''.join(m[2] for m in mm)
    if is_alt:
        read_len[r.query_length] += 1
        mismatch_slots[slots] += 1
        alt_positions_per_read.append((r.reference_start, slots, letters))

print('alt read lengths:', dict(read_len))
print('offsets-of-mismatches among alt reads (offset rel to variant, letters):')
for k, v in mismatch_slots.most_common(15):
    print('  ', k, ':', v)
print()
print('first 15 alt reads (ref_start, mismatch offsets, letters):')
for row in alt_positions_per_read[:15]:
    print('  ', row)

# mismatch pattern among ref reads for contrast (just slot counts top few)
print()
refslots = collections.Counter()
for r in fh.fetch(CHROM, POS0 - 200, POS0 + 200):
    if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    seq = r.query_sequence
    p, idx = r.reference_start, 0
    mm = []
    for op, ln in r.cigartuples or []:
        if op in (0, 7, 8):
            for k in range(ln):
                refpos = p + k
                if window.get(refpos) is not None and seq[idx + k] != window.get(refpos):
                    mm.append(refpos - POS0)
            p += ln; idx += ln
        elif op == 1:
            idx += ln
        elif op == 2:
            p += ln
        elif op == 4:
            idx += ln
        elif op == 3:
            p += ln
    if mm:
        refslots[tuple(sorted(mm))] += 1
print('ref-read mismatch slot patterns (top 10):')
for k, v in refslots.most_common(10):
    print('  ', k, ':', v)