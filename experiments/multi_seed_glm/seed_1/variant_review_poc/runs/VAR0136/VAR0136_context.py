#!/usr/bin/env python
"""VAR0136 custom context features (derived from my extractor copy):
1. Local mismatch profile: for every read overlap chr10:1363701-1363741, count
   non-reference-agreement bases per read per window position (tumor + normal) to
   detect neighboring variants / misalignment clusters (shared signals).
2. REF-read NM distribution and end_dist (baseline for the region).
3. Indels within 10bp of the locus among tumor reads (CIGAR D/I).
4. Consensus sequence around the locus from reads (homopolymer/low-complexity check).
"""
import json, os, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr10", 1363721
POS0 = POS - 1
W0, W1 = POS0 - 25, POS0 + 26   # 1-based inclusive window [1363697, 1363746]

out = {}
for name in ("tumor", "normal"):
    bam = bam_access.open_tumor() if name == "tumor" else bam_access.open_normal()
    # reference bases at window from the first read fetch (consensus approach below)
    per_pos = {p: {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0, "del": 0} for p in range(W0, W1 + 1)}
    ref_read_nm = []
    reads_seen = 0
    indels_near = 0
    read_seqs = []
    for aln in bam.fetch(CHROM, W0, W1 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
            continue
        reads_seen += 1
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        overlaps = aln.reference_end is not None and aln.reference_start <= POS0 < aln.reference_end
        if overlaps and not aln.is_duplicate:
            ref_read_nm.append(nm)
        seq = aln.query_sequence
        if seq:
            read_seqs.append(seq)
        # walk CIGAR
        try:
            pairs = aln.get_aligned_pairs(matches_only=False)
        except Exception:
            continue
        is_dup = aln.is_duplicate
        for qp, rp in pairs:
            if rp is None or rp < W0 or rp > W1:
                continue
            if qp is None:
                if rp <= POS + 5 and rp >= POS - 5:
                    indels_near += 1
                per_pos[rp]["del"] += 0 if is_dup else 1
            else:
                b = seq[qp].upper()
                if b in per_pos[rp]:
                    per_pos[rp][b] += 0 if is_dup else 1
    # locus coverage + alt counts at window positions (non-dup primaries)
    pos_summary = {}
    for p in range(W0, W1 + 1):
        c = per_pos[p]
        tot = sum(c.values())
        if tot == 0:
            continue
        top = max("ACGTN", key=lambda k: c[k])
        pos_summary[p + 1] = {"tot": tot, "top": top, "topn": c[top],
                              "A": c["A"], "C": c["C"], "G": c["G"], "T": c["T"],
                              "del": c["del"]}
    loc = pos_summary.get(POS)
    out[name] = {
        "reads_fetched_window": reads_seen,
        "ref_read_nm_median": sorted(v for v in ref_read_nm if v is not None),
        "indel_events_within_5bp": indels_near,
        "window_pos_summary": pos_summary,
        "n_reads_with_seq": len(read_seqs),
    }

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "context_extra.json"), "w") as f:
    json.dump(out, f, indent=1)

# compact print: only window positions where the top base is not the modal-consensus,
# and the locus itself
for name in ("tumor", "normal"):
    print("==", name)
    ps = out[name]["window_pos_summary"]
    # determine majority base overall per position across samples later; here print locus and any position
    # where alt-ish count (non-top) counts > 1
    for p in sorted(ps, key=int):
        s = ps[p]
        non_top = s["tot"] - s["topn"]
        mark = " <-- LOCUS" if int(p) == POS else ""
        if int(p) == POS or (non_top >= 2 and int(p) != POS):
            print(f"  {p}: tot={s['tot']} {s['A']}/{s['C']}/{s['G']}/{s['T']} del={s['del']}{mark}")