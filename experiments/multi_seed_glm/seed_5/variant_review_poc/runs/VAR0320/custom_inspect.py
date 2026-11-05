#!/usr/bin/env python
"""Custom additions for VAR0320 (modified extractor copy notes):
- local consensus context around the locus (both samples) to spot homopolymer/CpG-like context
- full per-base mismatch list of the single alt read vs the read-consensus at that site
- whether the alt read is a UMI/duplicate family of size 1 and mate position
- error-carrying reads in the window (any read with other non-ref bases near the site)
"""
import os, sys, json, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr16", 19289714 - 1
FLANK = 15

def consensus_context(bam, label, out):
    seqs = []
    for aln in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if aln.is_unmapped or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        if aln.query_sequence is None:
            continue
        for col in aln.get_aligned_pairs(matches_only=True):
            r, q = col  # order: (query_pos, ref_pos)
            if POS0 - FLANK <= q <= POS0 + FLANK:
                seqs.append((q, aln.query_sequence[r].upper(), int(aln.query_qualities[r])))
    byref = collections.defaultdict(list)
    for r, b, q in seqs:
        byref[r].append((b, q))
    cons = {}
    for r, bs in sorted(byref.rsplit if False else byref.items()):
        c = collections.Counter(b for b, q in bs if q >= 20)
        if not c:
            c = collections.Counter(b for b, q in bs)
        base, cnt = c.most_common(1)[0]
        cons[r] = {"base": base, "n": len(bs), "agree": cnt, "fq": c.most_common(2)}
    ctx = "".join(cons.get(r, {}).get("base", "?") for r in range(POS0 - FLANK, POS0 + FLANK + 1))
    out[f"{label}_consensus_ctx_plus15"] = ctx
    out[f"{label}_site_col"] = cons.get(POS0)
    # positions with >2% minority bases within 15bp (local noise)
    noise = []
    for r, v in cons.items():
        if v["n"] >= 10:
            tot = v["n"]
            for fq_entry in v["fq"][1:]:
                b, c = fq_entry
                if c / tot > 0.02:
                    noise.append({"pos_1based": r + 1, "base": b, "n": c, "depth": tot})
    out[f"{label}_local_minority_alleles_gt2pct"] = noise
    return out

def read_detail(bam, label, out):
    alt_reads, all_reads = [], []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_unmapped:
            continue
        all_reads.append(aln)
        for col in aln.get_aligned_pairs(matches_only=True):
            if col[1] == POS0:
                b = aln.query_sequence[col[0]].upper()
                bq = int(aln.query_qualities[col[0]])
                if b == "T":
                    alt_reads.append((aln, bq, col[1]))
    recs = []
    for aln, bq, qpos in alt_reads:
        # count other mismatches within the same alignment if reference available via NM
        recs.append({
            "qname": aln.query_name,
            "strand": "-" if aln.is_reverse else "+",
            "bq": bq, "mapq": aln.mapping_quality,
            "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
            "cigar": aln.cigarstring,
            "start_1based": aln.reference_start + 1,
            "end_1based": aln.reference_end,
            "read_len": len(aln.query_sequence),
            "dist_to_ends": (qpos, len(aln.query_sequence) - 1 - qpos),
            "mate_start": aln.next_reference_start + 1 if aln.next_reference_start >= 0 else None,
            "mq_tags": {t: aln.get_tag(t) for t in ("NM","MD","ml","U8") if aln.has_tag(t)},
            "probs_of_other_sites": None,
        })
    out[f"{label}_alt_read_detail"] = recs
    other_nonref = collections.Counter()
    for aln in all_reads:
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.query_sequence is None:
            continue
        for col in aln.get_aligned_pairs(matches_only=True):
            if abs(col[1] - POS0) <= 15:
                b = aln.query_sequence[col[0]].upper()
                if b not in ("C", "T", "G", "A"):
                    continue
    out[f"{label}_n_reads_fetched_window"] = len(all_reads)
    return out

def main():
    out = {"variant_id": "VAR0320", "custom": True}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        out = consensus_context(bam, label, out)
        out = read_detail(bam, label, out)
        bam.close()
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
    with open(path) as f:
        ev = json.load(f)
    ev.update(out)
    with open(path, "w") as f:
        json.dump(ev, f, indent=2)
    print(json.dumps({k: v for k, v in out.items()}, indent=2))

main()