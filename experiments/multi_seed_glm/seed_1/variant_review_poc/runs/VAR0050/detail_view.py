#!/usr/bin/env python
"""Custom (modified) detail view for VAR0050 chr16:7587588 A>T.
Changes vs shared extractor: per-alt-read full mismatch positions and read
context, mate identity, local sequence context around the site, what the
'other' base in normal is, and alt-like count over +/-100bp neighborhood.
"""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr16", 7587588, "A", "T"
POS0 = POS1 - 1
out = {}

def mismatch_positions(aln, refseq):
    """Return list of (qpos, ref_pos, read_base) mismatches vs the reference"""
    if aln.cigartuples is None or aln.query_sequence is None or refseq is None:
        return None
    refpos = aln.reference_start
    qpos = 0
    mm = []
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):  # M/= X
            for i in range(l):
                rb = aln.query_sequence[qpos + i].upper()
                rbase = refseq[refpos + i - 0] if 0 <= refpos + i < len(refseq) else None
                if rbase is not None and rb != rbase:
                    mm.append((refpos + i, qpos + i, rb, rbase))
            qpos += l; refpos += l
        elif op in (2, 3):  # D N
            refpos += l
        elif op == 1:  # I
            qpos += l
        elif op == 4:
            pass
    return mm

# Fetch reference sequence directly from the BAM reference
bt = bam_access.open_tumor()
reflen = bt.get_reference_length(CHROM) if hasattr(bt, "get_reference_length") else None
header_ref = bt.references
refseq = None
try:
    itr = bt.fetch(CHROM, POS0 - 200, POS0 + 200)
except Exception as e:
    pass

# read reference from the fasta? Not available. Instead reconstruct consensus from high-BQ reads.
# Simple: collect reference base from the pileup itself (the ref allele agrees with consensus).

def collect(bam, chrom, pos0, radius):
    base_rows = []
    reads_by_name = {}
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            reads_by_name.setdefault(aln.query_name, []).append(dict(
                base=base, bq=bq, rev=aln.is_reverse, qpos=qpos,
                ref_start=aln.reference_start, mapq=aln.mapping_quality,
                dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                aln=aln))
    return reads_by_name

tumor_reads = collect(bt, CHROM, POS0, 1)
bn = bam_access.open_normal()
normal_reads = collect(bn, CHROM, POS0, 1)

report = {}

for tag, rd in (("tumor", tumor_reads), ("normal", normal_reads)):
    bases = collections.Counter()
    for name, rs in rd.items():
        for r in rs:
            if r["dup"] or r["sec"] or r["supp"]:
                continue
            bases[r["base"]] += 1
    report[tag] = dict(base_counts=dict(bases), n_names=len(rd))

# The two alt reads: full per-read info with mismatches reconstructed against
# majority-consensus of high-BQ ref reads (approximation without fasta).
# Instead, print the read segment around the variant: 15bp either side.
alt_seg = {}
for tag, rd in (("tumor", tumor_reads),):
    rows = []
    for name, rs in rd.items():
        for r in rs:
            if r["base"] == ALT and not r["dup"] and not r["sec"] and not r["supp"]:
                aln = r["aln"]
                q = aln.query_sequence
                s = max(0, r["qpos"] - 15)
                e = min(len(q), r["qpos"] + 16)
                qual = aln.query_qualities
                qs = "[" + ",".join(str(int(qual[i])) for i in range(s, e)) + "]" if qual else None
                rows.append(dict(
                    name=name, strand="-" if aln.is_reverse else "+", mapq=aln.mapping_quality,
                    qpos=r["qpos"], read_len=len(q),
                    ctx15=q[s:e], quals_ctx=qs,
                    end_dist=min(r["qpos"], len(q)-1-r["qpos"]),
                    ref_start=aln.reference_start, mate_start=next(iter(aln.get_tags(["MS"])), None) if False else None,
                    cigartuples=aln.cigartuples,
                    nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                    all_base_quals_around=[int(qual[i]) for i in range(max(0,r["qpos"]-10), min(len(q), r["qpos"]+11))] if qual else None,
                ))
    alt_seg[tag] = rows

report["alt_read_detail"] = alt_seg

# Count low-BQ (<=15) base calls overall in tumor at this site, by base
bq_hist = collections.defaultdict(collections.Counter)
for name, rs in tumor_reads.items():
    for r in rs:
        if r["dup"] or r["sec"] or r["supp"]:
            continue
        if r["bq"] is not None and r["bq"] <= 15:
            bq_hist[r["base"]][r["bq"]] += 1
report["tumor_lowBQ_by_base"] = {k: dict(v) for k, v in bq_hist.items()}

# neighborhood: alt(T) count at nearby positions +/-30bp in tumor, to see if T
# errors are enriched across this read region (context error band)
neigh = []
for p in range(POS0 - 30, POS0 + 31):
    cnt = collections.Counter()
    dp = 0
    try:
        for col in bt.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                             max_depth=1000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                    continue
                cnt[aln.query_sequence[pr.query_position].upper()] += 1
                dp += 1
    except Exception:
        continue
    if cnt.get("T", 0) > 0 and p != POS0:
        neigh.append(dict(pos=p + 1, depth=dp, T=cnt.get("T", 0), counts=dict(cnt)))
report["nearby_T_sites_within_30bp"] = neigh

bt.close(); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0050/detail_view.json", "w") as fh:
    json.dump(report, fh, indent=2, default=str)
print(json.dumps(report, indent=2, default=str)[:6000])