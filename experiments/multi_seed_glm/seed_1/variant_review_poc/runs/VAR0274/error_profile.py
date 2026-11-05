"""Window error profile for VAR0274: per-position mismatch/base counts across all
primary reads, split by strand, +-10bp around chr15:61397584 (G>T).
Tests whether T-calls at the candidate (and neighbor) positions are elevated as a
strand-specific, context-dependent artifact."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 61397584, "G", "T"
POS0 = POS1 - 1
W = 10

bam = bam_access.open_tumor()
per_pos = {}          # refpos -> {strand:'+'/'-', base:count}
read_stats = {"n_reads": 0, "n_fwd": 0, "n_rev": 0}
for aln in bam.fetch(CHROM, POS0 - W, POS0 + W + 1):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail or aln.is_unmapped:
        continue
    if aln.reference_start is None or aln.reference_end is None:
        continue
    read_stats["n_reads"] += 1
    if aln.is_reverse:
        read_stats["n_rev"] += 1
    else:
        read_stats["n_fwd"] += 1
    strand = "-" if aln.is_reverse else "+"
    qs = aln.query_sequence
    qual = aln.query_qualities
    rps = aln.get_reference_positions()
    for q, r in enumerate(rps):
        if r is None or not (POS0 - W <= r <= POS0 + W):
            continue
        b = qs[q].upper()
        bq = int(qual[q]) if qual is not None else None
        d = per_pos.setdefault(r + 1, {"+": {}, "-": {}, "+_lowbq": {}, "-_lowbq": {}})
        d[strand][b] = d[strand].get(b, 0) + 1
        if bq is not None and bq < 20:
            d[strand + "_lowbq"][b] = d[strand + "_lowbq"].get(b, 0) + 1
bam.close()

print("reads in window:", read_stats)
for r in sorted(per_pos):
    if r == POS1:
        tag = " <-- CANDIDATE (ref G)"
    else:
        tag = ""
    d = per_pos[r]
    fp, rp = d["+"], d["-"]
    tot_f = sum(fp.values()); tot_r = sum(rp.values())
    mismatch_f = sum(v for b, v in fp.items())
    # dominant base = reference call
    print(f"{r}: FWD({tot_f}): {dict(sorted(fp.items(), key=lambda x: -x[1]))}  REV({tot_r}): {dict(sorted(rp.items(), key=lambda x: -x[1]))} lowBQ<20 F/R={d['+_lowbq']}/{d['-_lowbq']}{tag}")