#!/usr/bin/env python
"""Custom deep-dive for VAR0291 chr6:64138235 G>A (read-level only).

Changes vs shared extractor (noted for justification):
 1. Dumps per-read local sequence context (variant +/- 6bp) with per-base qualities
    for alt reads, so neighboring-mismatch clustering / local misalignment is visible.
 2. Fetches the MATE of each alt read and reports mate sequence at the locus
    (fragment-level consistency), strand, BQ at locus.
 3. Reports mismatch positions (relative to reference positions) within each alt read
    via get_aligned_pairs vs reference base at pos (from pileup consensus of ref reads).
 4. Alt counts at each position in a +/-4bp window (tumor & normal) to see whether the
    "alt" is part of a locally noisy patch.
 5. Per-read cycle position (qpos/qlen) and read length for alt reads.
No labels, no annotations: only the two alignment files via bam_access.
"""
import sys, os, json, statistics as st
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr6", 64138235, "G", "A"
pos0 = POS1 - 1
WIN = 6

out = {}

def bam_base(aln, p0):
    """base at reference pos0 for alignment, or None."""
    for qpos, rpos in aln.get_aligned_pairs(matches_only=False):
        if rpos == p0 and qpos is not None:
            seq = aln.query_sequence
            qual = aln.query_qualities
            if seq is None:
                return None
            b = seq[qpos].upper()
            bq = int(qual[qpos]) if qual is not None else None
            return (b, bq)
        if rpos is not None and rpos > p0:
            return ("DEL", None)
    return None

def ref_consensus(bam, p0):
    counts = {}
    for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
    return counts

def probe(bam, name):
    rec = {}
    # reference bases from consensus
    for d in range(-WIN, WIN + 1):
        rec[f"consensus_{d:+d}"] = ref_consensus(bam, pos0 + d)

    reads_at_locus = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None or aln.query_sequence is None:
                continue
            reads_at_locus.append((aln, pr.query_position))

    # context strings for each read at locus
    ctx_rows = []
    alt_reads = []
    for aln, qpos in reads_at_locus:
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        b = aln.query_sequence[qpos].upper()
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
        # local context: ref pos -> (base,bq) for pos +/- WIN
        lo = aln.reference_start
        hi = aln.reference_end or aln.reference_start
        ctx = {}
        rp = aln.reference_start
        for qpos2, rpos2 in aln.get_aligned_pairs():
            if rpos2 is not None and rpos2 >= pos0 - WIN and rpos2 <= pos0 + WIN:
                if qpos2 is not None:
                    ctx[rpos2] = (aln.query_sequence[qpos2].upper(),
                                  int(aln.query_qualities[qpos2]) if aln.query_qualities else None)
        frag = dict(
            qname=aln.query_name, base=b, bq=bq, strand=("-" if aln.is_reverse else "+"),
            mapq=int(aln.mapping_quality), start=int(aln.reference_start),
            read_len=aln.infer_read_length() or len(aln.query_sequence),
            qpos=qpos, cycle_frac=round(qpos / max(1, (aln.infer_read_length() or len(aln.query_sequence))), 3),
            context="".join(ctx.get(pos0 + d, "-")[0] if ctx.get(pos0 + d) else "." for d in range(-WIN, WIN + 1)),
            context_bq=[ (ctx[pos0 + d][1] if ctx.get(pos0 + d) else None) for d in range(-WIN, WIN + 1)],
        )
        ctx_rows.append(frag)
        if b == ALT:
            alt_reads.append((aln, frag))

    rec["n_reads_primary"] = len(ctx_rows)
    rec["alt_rows"] = [f for f in ctx_rows if f["base"] == ALT]
    rec["ref_rows_sample"] = [f for f in ctx_rows if f["base"] == REF][:3]

    # mate check for each alt read
    mates = []
    for aln, frag in alt_reads:
        try:
            maln = bam.mate(aln)
        except (ValueError, pysam.utils.SamtoolsError):
            mates.append(dict(qname=aln.query_name, mate_status="unavailable"))
            continue
        if maln is None:
            mates.append(dict(qname=aln.query_name, mate_status="missing"))
            continue
        mb = bq2 = None
        mp0 = pos0
        if maln.reference_start <= pos0 < (maln.reference_end or 0):
            got = bam_base(maln, pos0)
            if got:
                mb, bq2 = got
        mates.append(dict(qname=aln.query_name, mate_status="fetched",
                          mate_chrom=(maln.reference_name or "*"), mate_pos=int(maln.reference_start) + 1,
                          mate_strand=("-" if maln.is_reverse else "+"), mate_base_at_locus=mb,
                          mate_bq_at_locus=bq2, mate_mapq=int(maln.mapping_quality),
                          mate_start=int(maln.reference_start)))
    rec["alt_mates"] = mates

    # alt counts in +/-4 window
    win_counts = []
    for d in range(-4, 5):
        c = ref_consensus(bam, pos0 + d)
        ref_b = max(c, key=c.get) if c else None
        win_counts.append(dict(offset=d, refpos=pos0 + d + 1, counts=c,
                               consensus=ref_b, alt_n=c.get(ALT, 0)))
    rec["window_counts"] = win_counts
    out[name] = rec

bt = bam_access.open_tumor(); probe(bt, "tumor"); bt.close()
bn = bam_access.open_normal(); probe(bn, "normal"); bn.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0291/probe_context.json", "w") as fh:
    json.dump(out, fh, indent=2)

# console summary
for name in ("tumor", "normal"):
    r = out[name]
    print(f"== {name} ==")
    print(" consensus around locus:", {k: v for k, v in r["consensus_-3:+3"].items()} if False else "see json")
    print(" alt rows:")
    for f in r["alt_rows"]:
        print("   ", {k: f[k] for k in ("qname", "strand", "bq", "mapq", "start", "cycle_frac", "context")})
        print("     ctx_bq:", f["context_bq"])
    print(" mates:")
    for m in r["alt_mates"]:
        print("   ", m)
    print(" window alt counts:", [(w["offset"], w["counts"].get(ALT, 0), sum(w["counts"].values()), w["consensus"]) for w in r["window_counts"]])
    print(" consensus G>A region (offset: consensus):", [(w["offset"], w["consensus"]) for w in r["window_counts"]])