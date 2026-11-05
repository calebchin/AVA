#!/usr/bin/env python
"""Extra read-level views for VAR0090 (derived analysis only; no verdict).
Changes vs shared extractor: sequence context +-15bp in tumor reads; low-BQ alt
scan in NORMAL at any BQ; alt read-position distribution; fragment-family sizes;
binomial P(0 alts in normal | tumor VAF); nearby non-C/T alleles at this site."""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam
from scipy.stats import binom

CHROM, POS = "chr12", 25558675  # 1-based
POS0 = POS - 1
WIN = 15

def seq_context(bam, name):
    # consensus of aligned reads in window for a local-context view
    counts = {}
    per_read_ctx = []
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        if aln.query_sequence is None:
            continue
        seq = aln.query_sequence.upper()
        for p in aln.get_aligned_pairs():
            if p[0] is None or p[1] is None:
                continue
            if POS0 - WIN <= p[1] <= POS0 + WIN:
                counts.setdefault(p[1], {}).setdefault(seq[p[0]], 0)
                counts[p[1]][seq[p[0]]] += 1
        per_read_ctx.append(aln.query_name)
    ctx = []
    for p in sorted(counts):
        c = counts[p]
        best = max(c, key=c.get)
        tot = sum(c.values())
        rel = p - POS0
        ctx.append((rel, best, tot, round(c[best] / tot, 3)))
    return ctx

out = {}

# --- sequence context around the site in tumor reads (majority base per position)
bt = bam_access.open_tumor()
ctx = seq_context(bt, "tumor")
out["tumor_context_pm15"] = ["{}:{}(d{}f{})".format(r, b, tot, frac) for r, b, tot, frac in ctx]
# window consensus string, center = position 15 (0-based index)
s = "".join(b for _, b, _, _ in ctx)
out["tumor_win_string"] = s
out["tumor_win_center_base"] = s[WIN] if len(s) > WIN else None
# homopolymer runs in window around center
runs = []
cur = None; l = 0
for ch in s:
    if ch == cur: l += 1
    else:
        if cur: runs.append((cur, l, "?"))
        cur, l = ch, 1
runs.append((cur, l, "?"))
out["tumor_runs_top"] = sorted(runs, key=lambda x: -x[1])[:4]

# --- alt read-position distribution & fragment families (tumor)
pos_frac = []
fam = {}
for aln in bt.fetch(CHROM, POS0, POS0 + 1):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
        continue
    qpos = None
    for p in aln.get_aligned_pairs():
        if p[1] == POS0:
            qpos = p[0]
    if qpos is None or aln.query_sequence is None:
        continue
    base = aln.query_sequence[qpos].upper()
    if base == "T":
        qlen = aln.query_length or len(aln.query_sequence)
        pos_frac.append(round(qpos / (qlen - 1), 3))
        key = (aln.reference_start, "-" if aln.is_reverse else "+")
        fam.setdefault(key, 0)
        fam[key] += 1
bt.close()
out["alt_rel_pos"] = dict(n=len(pos_frac), mean=round(st.mean(pos_frac), 3) if pos_frac else None,
                          min=min(pos_frac) if pos_frac else None, max=max(pos_frac) if pos_frac else None)
out["alt_fragment_families_gt1"] = {str(k): v for k, v in fam.items() if v > 1}

# --- NORMAL: any T at all, at zero base-quality floor
bn = bam_access.open_normal()
t_any = 0; t_bq = []; n_ref = 0
for aln in bn.fetch(CHROM, POS0, POS0 + 1):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
        continue
    qpos = None
    for p in aln.get_aligned_pairs():
        if p[1] == POS0:
            qpos = p[0]
    if qpos is None or aln.query_sequence is None:
        continue
    base = aln.query_sequence[qpos].upper()
    bq = None
    if aln.query_qualities is not None:
        bq = int(aln.query_qualities[qpos])
    if base == "T":
        t_any += 1; t_bq.append(bq)
    elif base == "C":
        n_ref += 1
bn.close()
out["normal_T_reads_any_quality"] = t_any
out["normal_T_bqs"] = t_bq
out["normal_C_reads"] = n_ref
out["normal_binom_P0_given_tumor_vaf"] = None
if t_any == 0 and pos_frac:
    n_alt_t = len(pos_frac)
    # recompute tumor VAF with same primary filter
bt = bam_access.open_tumor()
ta = 0; tc = 0
for aln in bt.fetch(CHROM, POS0, POS0 + 1):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
        continue
    for p in aln.get_aligned_pairs():
        if p[1] == POS0 and p[0] is not None:
            b = aln.query_sequence[p[0]].upper()
            if b == "T": ta += 1
            elif b == "C": tc += 1
            break
bt.close()
vaf = ta / (ta + tc) if (ta + tc) else None
out["tumor_vaf_recheck"] = vaf
out["normal_T_reads_any_quality_recheck"] = t_any
if vaf is not None:
    out["normal_binom_P0_given_tumor_vaf"] = round(float(binom.pmf(0, n_ref + t_any, vaf)), 8)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0090/evidence.json") as fh:
    ev = json.load(fh)
ev["derived"] = out
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0090/evidence.json", "w") as fh:
    json.dump(ev, fh, indent=2)
print(json.dumps(out, indent=2))