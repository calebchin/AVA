import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 72568376
WIN = 100

def scan(fh, label):
    mismatch_counts = collections.Counter()   # (chrom_pos_offset, refbase>altbase) local
    end_mismatch = 0
    reads = fh.fetch("chr17", POS-1-WIN, POS-1+WIN)
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None: continue
        # reference-position-aligned mismatch scan
        pairs = r.get_aligned_pairs(matches_only=False)
        # build ref->query map
        refq = {}
        for rp, qp in pairs:
            if rp is None or qp is None: continue
            refq[rp] = qp
        rl = r.reference_length
        start = r.reference_start
        # distance to nearest read end along reference
        for rp, qp in refq.items():
            b = seq[qp]
            if b in "ACGT":

                pass
        # count C>T vs G>A mismatches (deamination-like)
        off = POS - start
        d_end = min(off, rl - off)
        if d_end < 20:
            end_mismatch += 1
    return end_mismatch

# Custom: for each read overlapping POS, tally all mismatches by type and by distance from read end

def mism_by_readend(fh, label):
    by_type_end = collections.Counter()
    by_type_mid = collections.Counter()
    alt_reads_enddist = []
    for r in fh.fetch("chr17", POS-1-WIN, POS-1+WIN):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        seq = r.query_sequence
        if seq is None: continue
        ref = r.get_reference_sequence()
        rp_list = [p[0] for p in r.get_aligned_pairs(matches_only=True)]
        q_list = [p[1] for p in r.get_aligned_pairs(matches_only=True)]
        rl = r.reference_length
        off = POS - r.reference_start
        d_end = min(off, rl - off)
        has_alt = False
        for rp, qp in zip(rp_list, q_list):
            rb = ref[rp - r.reference_start].upper() if 0 <= rp - r.reference_start < len(ref) else None
            qb = seq[qp].upper()
            if rb in "ACGT" and qb in "ACGT" and rb != qb:
                key = f"{rb}>{qb}{qb.lower() in 'ct' and rb.lower()=='c' and '+' and ''}"
                b = f"{rb}>{qb}"
                if d_end < 20:
                    by_type_end[b] += 1
                else:
                    by_type_mid[b] += 1
                if rp + 1 == POS:
                    has_alt = True
        if has_alt:
            alt_reads_enddist.append(d_end)
    print(f"== {label} ==")
    print(" mismatches within 20bp of read end:", dict(sorted(by_type_end.items(), key=lambda x:-x[1])))
    print(" mismatches in read interior:", dict(sorted(by_type_mid.items(), key=lambda x:-x[1])[:8]))
    print(" alt reads end-distance:", sorted(alt_reads_enddist))

t = open_tumor(); n = open_normal()
mism_by_readend(t, "TUMOR")
mism_by_readend(n, "NORMAL")
