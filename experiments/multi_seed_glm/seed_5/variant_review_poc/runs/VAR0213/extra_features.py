#!/usr/bin/env python
"""Extra per-read context features for VAR0213 (custom copy, not the shared script)."""
import json, sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0, REF, ALT = "chr14", 31824553, "C", "T"
WIN = 120  # look at mismatches within this window of the locus

out = {}

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = []
    for r in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate:
            continue
        if r.query_sequence is None:
            continue
        seq = r.query_sequence.upper()
        quals = r.query_qualities
        # aligned pairs to find mismatches inside window
        mism = []  # (refpos, readpos, refbase, readbase, bq)
        try:
            pairs = r.get_aligned_pairs()
        except Exception:
            pairs = []
        refseq = r.get_reference_sequence().upper() if False else None
        # use pileup-based: compute via pairs and reference from position
        # simpler: use pysam comparison against reference via r.get_aligned_pairs with seq
        for p in pairs:
            if p[0] is None or p[1] is None:
                continue
            rp = p[1]
            if not (POS0 - WIN <= rp <= POS0 + WIN):
                continue
            q = p[0]
            base = seq[q]
            # reference base unknown without fasta; approximate: mismatch = base != ref at POS0 else count NM-based
            is_alt_site = (rp == POS0)
            bq = int(quals[q]) if quals is not None else None
            mism.append((rp, q, base, bq, is_alt_site))
        # distance of read span relative to locus
        reads.append(dict(start=r.reference_start, end=r.reference_end,
                          ref_start=int(r.reference_start), rev=r.is_reverse,
                          nm=("NM" in dict(r.tags) and dict(r.tags)["NM"]) or None))
    # For mismatch identification we need the reference; infer ref base per position by consensus.
    # Build consensus per position over reads.
    cols = {}
    for r in reads:
        pass
    out[name] = {"n_reads_spanning": len(reads)}

def consensus_mismatch_profile(bam, chrom, pos0, window):
    """For each read, list read-positions of mismatches vs local consensus, weighted by BQ."""
    lo, hi = pos0 - window, pos0 + window + 1
    recs = []
    for r in bam.fetch(chrom, lo, hi):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate:
            continue
        if r.query_sequence is None:
            continue
        recs.append(r)
    # consensus of query bases at each ref position (majority)
    from collections import Counter, defaultdict
    cons = {}
    qmaps = []
    for r in recs:
        qm = {}
        for p in r.get_aligned_pairs():
            if p[0] is not None and p[1] is not None and lo <= p[1] < hi:
                qm[p[1]] = p[0]
        qmaps.append((r, qm))
        for rp, q in qm.items():
            cols.setdefault(rp, Counter())[r.query_sequence[q].upper()] += 1
    for rp, c in cols.items():
        cons[rp] = c.most_common(1)[0][0]
    prof = []
    for r, qm in qmaps:
        mm = []
        for rp, q in qm.items():
            b = r.query_sequence[q].upper()
            if b != cons.get(rp, b):
                bq = int(r.query_qualities[q]) if r.query_qualities is not None else None
                mm.append(dict(refpos=rp, readpos=q, base=b, cons=cons.get(rp),
                               bq=bq, dist_from_pos=rp - pos0))
        qlen = r.query_length or len(r.query_sequence)
        end_dist_min = min(qm.get(pos0, 0), qlen - 1 - qm.get(pos0, 0)) if pos0 in qm else None
        prof.append(dict(
            name=r.query_name, rev=bool(r.is_reverse), mapq=int(r.mapping_quality),
            ref_start=int(r.reference_start), qlen=qlen, nm=None, end_dist=end_dist_min,
            mism_len=len(mm),
            mism=sorted(mm, key=lambda d: -d["bq"] if d["bq"] is not None else 0)[:8],
            at_site=[m for m in mm if m["refpos"] == pos0],
        ))
    for p in prof:
        if p["nm"] is None:
            pass
    return prof

full = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    prof = consensus_mismatch_profile(bam, CHROM, POS0, WIN)
    alt_reads = [p for p in prof if p["at_site"] and p["at_site"][0]["base"] == ALT]
    ref_reads = [p for p in prof if not p["at_site"]]
    ref_nm = [p["mism_len"] for p in ref_reads]
    full[name] = dict(
        window=WIN,
        consensus_ref=None,
        alt_read_profiles=alt_reads,
        ref_mism_len_median=(st.median(ref_nm) if ref_nm else None),
        ref_mism_len_mean=(round(st.mean(ref_nm), 2) if ref_nm else None),
        ref_mism_len_p90=(sorted(ref_nm)[int(0.9 * len(ref_nm))] if ref_nm else None),
        ref_mism_len_max=(max(ref_nm) if ref_nm else None),
        n_ref=len(ref_nm),
    )

print(json.dumps(full, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0213/extra_features.json", "w") as f:
    json.dump(full, f, indent=1)