#!/usr/bin/env python
"""VAR0118 view 2: local reference context via read consensus; mismatch offsets per read;
   per-strand mismatch spectrum (checks C->T deamination signature on reverse reads);
   reads spanning +/- 40bp window."""
import os, sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1 = "chr7", 77064413
LO, HI = POS1 - 40, POS1 + 40  # 1-based inclusive window
out = {}

def consensus_and_reads(bam):
    # consensus per position from high-quality (BQ>=30) primary reads
    counts = {p: collections.Counter() for p in range(LO - 1, HI)}
    alt_reads, ref_reads = [], []
    for col in bam.pileup(CHROM, LO - 1, HI, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (LO - 1 <= p < HI):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            bq = int(aln.query_qualities[qp]) if aln.query_qualities else 0
            if bq >= 30:
                counts[p][base] += 1
            entry = (aln, qp, base, bq, p)
            if p == POS1 - 1:
                if base == "A":
                    alt_reads.append(entry)
                elif base == "G" and bq >= 30:
                    ref_reads.append(entry)
    cons = {}
    for p in sorted(counts):
        c = counts[p]
        if c:
            cons[p] = c.most_common(1)[0][0]
    return cons, alt_reads, ref_reads

def read_mismatch_offsets(aln, cons):
    """Offsets of positions where the read disagrees with the read-derived consensus,
    aligned to the reference positions the CIGAR covers. Returns [(refpos-POS1, readbase, consbase, bq, strand)]."""
    mm = []
    seq, quals = aln.query_sequence, aln.query_qualities
    qpos = 0
    rpos = aln.reference_start
    if aln.cigartuples is None:
        return mm
    for op, l in aln.cigartuples:
        if op in (0, 7, 8):
            for i in range(l):
                rp = rpos + i
                cb = cons.get(rp)
                if cb and seq[qpos + i].upper() != cb:
                    mm.append((rp - POS1, seq[qpos + i].upper(), cb,
                               int(quals[qpos + i]) if quals else None))
            qpos += l; rpos += l
        elif op == 1:
            qpos += l
        elif op == 2:
            rpos += l
        elif op == 4:
            qpos += l
        elif op in (3, 6):
            rpos += l
    return mm

res = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    cons, alt_entries, ref_entries = consensus_and_reads(bam)
    # site context
    ctx = "".join(cons.get(p, "?") for p in range(POS1 - 15, POS1 + 15))
    site = cons.get(POS1 - 1, "?")
    # mismatch spectrum per strand using ref-supporting reads: which consensus base -> read base
    spec = collections.defaultdict(collections.Counter)  # (strand, consbase->readbase)
    for aln, qp, base, bq, p in []: pass
    for col in bam.pileup(CHROM, LO - 1, HI, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=25, ignore_overlaps=False):
        p = col.reference_pos
        if not (LO - 1 <= p < HI):
            continue
        cb = cons.get(p)
        if not cb:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None:
                continue
            rb = aln.query_sequence[qp].upper()
            if rb != cb:
                bq = int(aln.query_qualities[qp]) if aln.query_qualities else 0
                strand = "rev" if aln.is_reverse else "fwd"
                spec[(strand, f"{cb}>{rb}")][(p - POS1, bq, int(aln.mapping_quality))] += 1
    # summarize mismatch spectrum at G reference positions specifically
    g_spec = {k: sum(v.values()) for k, v in spec.items() if k[1].startswith("G>")}
    g_detail = {str(k): sorted(v.keys()) for k, v in spec.items() if k[1].startswith("G>")}
    # alt read mismatch shapes
    alt_shapes = []
    for aln, qp, base, bq, p in alt_entries:
        mm = read_mismatch_offsets(aln, cons)
        alt_shapes.append(dict(
            strand="-" if aln.is_reverse else "+", mapq=int(aln.mapping_quality),
            read_len=len(aln.query_sequence), qpos=qp,
            dist_to_read_end=min(qp, len(aln.query_sequence) - 1 - qp),
            site_bq=bq,
            offsite_mismatches=[m for m in mm if m[0] != 0],
        ))
    ref_shapes = []
    for aln, qp, base, bq, p in ref_entries:
        mm = read_mismatch_offsets(aln, cons)
        ref_shapes.append(dict(
            strand="-" if aln.is_reverse else "+", mapq=int(aln.mapping_quality),
            site_bq=bq, offsite_mismatches=[m for m in mm if m[0] != 0]))
    res[tag] = dict(
        consensus_site_base=site, context_15bp=ctx,
        alt_read_shapes=alt_shapes,
        n_ref_offsite_mm=sum(1 for r in ref_shapes if r["offsite_mismatches"]),
        ref_offsite_mm_total=sum(len(r["offsite_mismatches"]) for r in ref_shapes),
        ref_mean_offsite_mm=round(sum(len(r["offsite_mismatches"]) for r in ref_shapes) / max(len(ref_shapes), 1), 3),
        g_mismatch_spectrum_counts=g_spec,
        g_mismatch_spectrum_detail=g_detail,
        g_mismatch_spectrum_detail_str={json.dumps(k): sorted(v.keys()) for k, v in spec.items() if k[1].startswith("G>")},
    )
    bam.close()

def _sanitize(obj):
    if isinstance(obj, dict):
        return {str(k): _sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize(v) for v in obj]
    return obj

outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "context_features.json")
with open(outp, "w") as fh:
    json.dump({"window": [LO, HI], "site_consensus": _sanitize(res), "POS1": POS1}, fh, indent=2)
print(json.dumps({"window": [LO, HI], "site_consensus": res}, indent=2))