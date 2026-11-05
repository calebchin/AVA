#!/usr/bin/env python
"""Custom local-context view for VAR0340 (chr2:70857554 A>T).

Uses bam_access handles directly. Derives, for a +/-40bp window:
  - per-position base counts and depth in TUMOR and NORMAL
  - tumor-vs-normal disagreement per position (proxy for mismatch burden,
    no reference fasta needed: normal consensus acts as reference)
  - indel events (CIGAR I/D) within the window
  - mismatch positions of the NM>=2 tumor reads (are second mismatches
    clustered -> misalignment artifact, or a single shared nearby variant)
No verdict here.
"""
import os, sys, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr2", 70857554
WIN = 40
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0340"

def window_pileup(bam, label):
    p0 = POS1 - 1
    cols = {}
    indels = []
    mism_read = []   # per-read list of (pos, base) disagreeing with normal consensus? filled later
    read_mismatch_pos = {}
    for col in bam.pileup(CHROM, p0 - WIN, p0 + WIN + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        if rp is None or rp < p0 - WIN or rp > p0 + WIN:
            continue
        counts = {}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                counts["--"] = counts.get("--", 0) + 1
                continue
            b = aln.query_sequence[qpos].upper()
            counts[b] = counts.get(b, 0) + 1
            read_mismatch_pos.setdefault(aln.query_name + "_%d_%s" % (aln.reference_start, "-" if aln.is_reverse else "+"), []).append((rp + 1, b))
        cols[rp + 1] = counts
    return cols, read_mismatch_pos

def base_counts(bam, label):
    # also collect CIGAR indel events overlapping the window
    p0 = POS1 - 1
    indels = []
    for aln in bam.fetch(CHROM, p0 - WIN, p0 + WIN):
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if aln.cigartuples:
            op_pos = aln.reference_start
            for op, length in aln.cigartuples:
                if op in (1, 2):
                    if p0 - WIN <= op_pos <= p0 + WIN:
                        indels.append((aln.query_name, "I" if op == 1 else "D", length, op_pos + 1))
                if op not in (4,):
                    op_pos += length
    return indels

tcols, tmiss = window_pileup(bam_access.open_tumor(), "tumor")
ncols, nmiss = window_pileup(bam_access.open_normal(), "normal")
tind = base_counts(bam_access.open_tumor(), "tumor")
nind = base_counts(bam_access.open_normal(), "normal")

rows = []
for rp in sorted(tcols):
    t, n = tcols[rp], ncols.get(rp, {})
    depth = sum(t.values())
    top = max(t, key=t.get) if t else None
    frac_t = round(t.get(top, 0) / depth, 3) if depth else None
    dn = sum(n.values())
    topn = max(n, key=n.get) if n else None
    rows.append({"pos": rp, "tumor_top": top, "tumor_frac": frac_t, "t_depth": depth,
                 "normal_top": topn, "normal_frac": round(n.get(topn, 0) / dn, 3) if dn else None,
                 "n_depth": dn, "t_counts": t, "n_counts": n})

res = {
    "window": [POS1 - WIN, POS1 + WIN],
    "positions_disagreeing_with_normal_consensus": [
        r for r in rows if r["tumor_top"] and r["normal_top"] and r["tumor_top"] != r["normal_top"] and r["tumor_frac"] > 0.2
    ],
    "indels_tumor": tind,
    "indels_normal": nind,
    "n_tumor_reads_with_multiple_disagreements": None,
    "tumor_row_summary": rows,
}
# for NM>=2-style reads: reads disagreeing at >1 window position
multi = [(k, v) for k, v in tmiss.items()
         if sum(1 for (pos, b) in v if ncols.get(pos - 1, {}) and b != max(ncols[pos - 1], key=ncols[pos - 1].get)) > 1]
res["n_tumor_reads_with_multiple_disagreements"] = len(multi)
res["examples_multi_disagreement_reads"] = [{"read": k, "positions": v[:6]} for k, v in multi[:8]]

with open(os.path.join(OUT, "custom_window_check.json"), "w") as f:
    json.dump(res, f, indent=1, default=str)

print("disagree positions:", len(res["positions_disagreeing_with_normal_consensus"]))
for r in res["positions_disagreeing_with_normal_consensus"]:
    print(r["pos"], "tumor", r["tumor_top"], r["tumor_frac"], r["t_depth"], "| normal", r["normal_top"], r["normal_frac"], r["n_depth"])
print("multi-disagree reads:", res["n_tumor_reads_with_multiple_disagreements"])
for e in res["examples_multi_disagreement_reads"]:
    print(e["read"], e["positions"])
print("indels tumor:", tind[:10], "n=", len(tind))
print("indels normal:", nind[:10], "n=", len(nind))
print("tumor depth summary near center:",
      [(r["pos"], r["t_depth"]) for r in rows if 70857550 <= r["pos"] <= 70857558])