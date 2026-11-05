import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 65861039
ALT = "A"
def mismatch_positions(aln, pos0, win=15):
    res = []
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return res
    for q, r, s in pairs:
        if r is None or q is None or s is None:
            continue
        if abs(r - pos0) > win:
            continue
        b = aln.query_sequence[q].upper()
        if b != s.upper():
            res.append((r + 1, b, s.upper()))
    return res

bam = bam_access.open_tumor()
alt = []
refshort = []
for c in bam.pileup("chr12", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                    max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if c.reference_pos != POS0:
        continue
    for pr in c.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        b = aln.query_sequence[qpos].upper()
        if b != ALT:
            continue
        if aln.is_secondary or aln.is_supplementary:
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        info = dict(
            name=aln.query_name,
            dup=int(aln.is_duplicate),
            rev=int(aln.is_reverse),
            cig=aln.cigarstring,
            readlen=qlen,
            qpos=qpos,
            qfrac=round(qpos / max(1, qlen - 1), 3),
            mapq=int(aln.mapping_quality),
            tlen=int(aln.template_length),
            mate_start=int(aln.next_reference_start),
            mism=mismatch_positions(aln, POS0),
        )
        alt.append(info)
bam.close()

for a in sorted(alt, key=lambda x: x["name"]):
    print(a)

# how many ref reads are short (<=60bp)? overall read-length distribution
bam = bam_access.open_tumor()
lens = {}
short_mism = []
for c in bam.pileup("chr12", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                    max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if c.reference_pos != POS0:
        continue
    for pr in c.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        b = aln.query_sequence[qpos].upper()
        lens[qlen] = lens.get(qlen, 0) + 1
        if b == "T" and qlen <= 60:
            short_mism.append(mismatch_positions(aln, POS0))
bam.close()
print("readlen_hist:", dict(sorted(lens.items())))
nn = [len(m) for m in short_mism]
print("short_ref_reads:", len(nn), "mism within 15bp mean:", sum(nn) / len(nn) if nn else None)