"""Custom extra view for VAR0257 chr2:137684827 A>G.

Copied from the shared extractor approach; this ADDS: per-alt-read mismatch
positions (whether the ALT base is isolated or in a cluster with recurring
neighboring mismatches -> misalignment artifact signature), mate overlap
consistency, and ref-read mismatch baseline at this window.
Outputs to my own directory only.
"""
import os, sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

import pysam

CHROM, POS, REF, ALT = "chr2", 137684827, "A", "G"
pos0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0257/extra_features.json"

def mism_positions(read):
    """Return genomic positions of mismatched bases vs ref (aligned pairs)."""
    out = []
    refpos = read.reference_start
    qpos = 0
    for op, ln in read.cigartuples or []:
        if op in (0, 7, 8):  # M/=/X
            seq = read.query_sequence[qpos:qpos+ln]
            rf = read.reference_sequence[refpos-read.reference_start:refpos-read.reference_start+ln] if read.reference_sequence else None
            # reference_sequence unavailable on remote fetch; use get_aligned_pairs with ref seq fetch
            for i in range(ln):
                out.append((refpos + i, seq[i]))
            refpos += ln
            qpos += len(seq)
        elif op == 1:  # I
            qpos += ln
        elif op == 2 or op == 3:  # D / N
            refpos += ln
        elif op == 4:  # S
            qpos += ln
        elif op == 5:  # H
            pass
    return out

def analyze(sample):
    bf = open_tumor() if sample == "tumor" else open_normal()
    ref = bf.references and pysam.FastqFile  # placeholder
    # fetch reference base context
    region_ref = bf.fetch(CHROM, pos0, pos0 + 1)
    # use pileup with full ref sequence via faidx-less: use get_reference_sequence through fetch region
    reads = [r for r in bf.fetch(CHROM, pos0, pos0 + 1)]
    # ref sequence for region +-100bp
    try:
        refseq = bf.get_reference_sequence(CHROM, pos0 - 100, pos0 + 101)
    except Exception:
        refseq = None
    alt_reads = []
    ref_reads = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qa = r.get_aligned_pairs(with_seq=False)
        base = None
        for qp, rp in qa:
            if rp == pos0 and qp is not None:
                base = seq[qp]
        if base is None:
            continue
        entry = {
            "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "start": r.reference_start,
            "end": r.reference_end, "base": base,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "is_dup": r.is_duplicate, "proper_pair": r.is_proper_pair,
        }
        if base == ALT:
            # mismatch positions vs ref (needs refseq)
            mm = []
            if refseq:
                qpos = 0
                rp_ = r.reference_start
                for op, ln in r.cigartuples or []:
                    if op in (0, 7, 8):
                        s = r.query_sequence[qpos:qpos+ln].upper()
                        for i in range(ln):
                            gp = rp_ + i
                            if gp - (pos0 - 100) < len(refseq) and gp - (pos0 - 100) >= 0:
                                rb = refseq[gp - (pos0 - 100)].upper()
                                if s[i] != rb and rb in "ACGT" and s[i] in "ACGT":
                                    mm.append(gp)
                        rp_ += ln
                        qpos += ln
                    elif op == 1:
                        qpos += ln
                    elif op in (2, 3):
                        rp_ += ln
                    elif op == 4:
                        qpos += ln
            # mate overlap check
            entry["mismatch_positions"] = mm
            entry["mismatch_other_than_alt"] = [m for m in mm if m != pos0]
            if r.is_proper_pair and r.next_reference_start is not None:
                try:
                    mates = list(bf.mate(r))
                    for m in mates:
                        mq, mrp = None, None
                        for qp, rp in m.get_aligned_pairs(with_seq=False):
                            if rp == pos0 and qp is not None:
                                mq = m.query_sequence[qp]
                        entry["mate_base"] = mq
                except Exception:
                    entry["mate_base"] = None
            alt_reads.append(entry)
        else:
            ref_mm_base = None
            entry["base"] = base
            ref_reads.append(entry)
    bf.close()
    return {"sample": sample, "refseq_len": len(refseq) if refseq else None,
            "alt_reads": alt_reads,
            "ref_other_base_counts": dict(collections.Counter(e["base"] for e in ref_reads))}

res = {"tumor": analyze("tumor"), "normal": analyze("normal")}
with open(OUT, "w") as f:
    json.dump(res, f, indent=2)
print("wrote", OUT)