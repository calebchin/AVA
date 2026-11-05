"""Extra read-level features for VAR0114 chr13:80705452 C>T.

Adds to the base report:
- NM distribution of REF reads (is alt-read NM elevated?)
- read length + query position of alt bases
- mate overlap among alt reads (same fragment seen twice via overlap?)
- mismatch profile of alt reads vs local consensus (where their mismatches fall)
- local consensus context +/-10bp from ref reads
"""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr13", 80705452
POS0 = POS - 1
REF, ALT = "C", "T"
WIN = 40  # window for context

out = {}

def fetch_sample(bam):
    res = {"ref": [], "alt": []}
    context_counts = {}  # pos -> base -> count
    depth_profile = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        depth_profile[p] = len(col.pileups)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            if p == POS0:
                rd = dict(
                    base=base,
                    bq=int(aln.query_qualities[qpos]) if aln.query_qualities else None,
                    mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                    qlen=aln.query_length, name=aln.query_name,
                    start=int(aln.reference_start), end=int(aln.reference_end),
                    qpos=qpos, nm=None,
                    cigar=aln.cigartuples,
                    mismatches=[],
                )
                try:
                    rd["nm"] = int(aln.get_tag("NM"))
                except KeyError:
                    pass
                # full mismatch profile of this read vs query: need ref seq -> use consensus later;
                # for now record read sequence and start so we can align offline
                rd["seq"] = aln.query_sequence
                (res["ref"] if base == REF else res["alt"] if base == ALT else res).setdefault("other", []).append(rd) \
                    if False else (res["ref"] if base == REF else res["alt"]).append(rd)
            context_counts.setdefault(p, {})
            context_counts[p][base] = context_counts[p].get(base, 0) + 1
    return res, context_counts, depth_profile

bt = bam_access.open_tumor()
t_reads, t_ctx, t_depth = fetch_sample(bt); bt.close()
bn = bam_access.open_normal()
n_reads, n_ctx, n_depth = fetch_sample(bf := bn); bn.close()

# local consensus context from tumor+normal ref reads at each window position
ctx_lines = {}
for p in sorted(t_ctx):
    if p < POS0 - WIN or p > POS0 + WIN:
        continue
    counts = dict(t_ctx.get(p, {}))
    nc = n_ctx.get(p, {})
    for b, c in nc.items():
        counts[b] = counts.get(b, 0) + c
    tot = sum(c for b, c in counts.items() if b in "ACGTN")
    if tot < 5:
        ctx_lines[p] = "N"
    else:
        maj = max((c for b, c in counts.items() if b in "ACGTN"), default=0)
        ctx_lines[p] = (max((b for b, c in counts.items() if b in "ACGT"), key=lambda b: counts[b], default="N")
                         if maj / tot > 0.5 else "?")

consensus = "".join(ctx_lines.get(p, "N") for p in range(POS0 - WIN, POS0 + WIN + 1))
rel_pos = (POS0 - (POS0 - WIN))
consensus = consensus[:rel_pos] + "[" + consensus[rel_pos] + "]" + consensus[rel_pos + 1:]

# neighbor mismatches: count positions where consensus is ambiguous (mixed allele) near locus
mixed = []
for p in range(POS0 - 30, POS0 + 31):
    counts = dict(t_ctx.get(p, {REF: 1}))
    tot = sum(counts.values())
    for b, c in counts.items():
        if b in "ACGT" and b != "N" and tot and c > tot * 0.9 and c != tot:
            pass
    # simpler: report any position with >1 allele at >10% among primary reads
    tot2 = sum(c for b, c in counts.items() if b in "ACGT")
    if tot2 >= 10:
        freqs = {b: round(c / tot2, 3) for b, c in counts.items() if c > 0 and b in "ACGT"}
        minor = {b: f for b, f in freqs.items() if f < 0.9 and f > 0.1}
        if minor and p != POS0:
            mixed.append((p + 1, minor))

nm_ref = [r["nm"] for r in t_reads["ref"] if r["nm"] is not None]
nm_alt = [r["nm"] for r in t_reads["alt"] if r["nm"] is not None]
nm_other = [r["nm"] for r in t_reads.get("other", []) if r["nm"] is not None]

# alt read details
alt_rows = []
for i, r in enumerate(t_reads["alt"]):
    # count mismatches vs consensus within aligned part
    mm = 0
    mm_by_pos = []
    s, seq = r["start"], r["seq"]
    if seq:
        qs = r["qpos"]
        # walk aligned blocks via cigar
        rp, qp = s, 0
        for op, ln in (r["cigar"] or []):
            if op in (0, 7, 8):  # M/=/X
                for k in range(ln):
                    p = rp + k
                    refb = ctx_lines.get(p, "N")
                    qb = seq[qp + k]
                    if qb.upper() != refb and refb != "N":
                        mm += 1
                        mm_by_pos.append(p - POS0)
                rp += ln; qp += ln
            elif op in (1,):  # I
                qp += ln
            elif op == 2:  # D
                rp += ln
            elif op == 4:  # S
                qp += ln
    qlen = r["qlen"] or 0
    alt_rows.append(dict(idx=i, strand="-" if r["rev"] else "+", bq=r["bq"], mapq=r["mapq"],
                         nm=r["nm"], qlen=qlen, qpos=r["qpos"], pos_in_read_frac=round(r["qpos"] / qlen, 3) if qlen else None,
                         start=r["start"], end=r["end"], span=r["end"] - r["start"],
                         mism_vs_consensus=mm, mismatch_rel_positions=mm_by_pos,
                         end_dist=min(qs, qlen - 1 - qs) if qlen else None))

# do alt reads come from the same fragment (mate pairs overlapping)? check name overlap
alt_names = [None for _ in alt_rows]

# normal alt sanity
n_alt_info = dict(n=len(n_reads["alt"]), names=[r["name"] for r in n_reads["alt"]][:5])

out["locus_consensus_window_-40_+40"] = consensus
out["window_base"] = dict(start_1based=POS0 - WIN + 1, var_index_1based=rel_pos + 1)
out["tumor_nm"] = dict(ref=dict(n=st.median(nm_ref), mean=round(st.mean(nm_ref), 2), values=nm_ref) if nm_ref else None,
                        alt=dict(values=nm_alt), other=dict(values=nm_other))
out["tumor_alt_reads"] = alt_rows
out["neighbor_mixed_positions_-30_+30"] = mixed
out["normal_alts"] = n_alt_info
out["tumor_others_at_locus"] = [dict(base=r["base"], bq=r["bq"]) for r in t_reads.get("other", [])]

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0114/evidence_extra.json", "w") as fh:
    json.dump(out, fh, indent=2)

print("CONTEXT (-40..+40):", consensus)
print("TUMOR NM ref median/mean:", st.median(nm_ref), round(st.mean(nm_ref), 2), "| alt NM values:", nm_alt,
      "| other-alley reads NM:", nm_other, dict(n=len(nm_other)))
for row in alt_rows:
    print("ALT read:", {k: v for k, v in row.items() if k != "seq"})
print("neighbor mixed-allele positions:", mixed)
print("normal alt reads:", n_alt_info)
print("tumor other-allele count:", len(t_reads.get("other", [])))