#!/usr/bin/env python
# VAR0134 custom extractor -- modified copy of
# scripts/extract_pileup_features.py (unchanged baseline features), ADDING:
#   (a) sequence context around the locus from consensus of ref reads
#   (b) per-read alt cycle position (qpos and rel-to-read-start/end) and read length
#   (c) strand- and direction-specific mismatch spectrum in a +/-100bp window
#       (is forward-strand C>T error systematically elevated in tumor vs normal?)
#   (d) alt read full records: ref_start, mate info, base qualities around the site
import json, os, sys, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr9", 2503017, "C", "T"
POS0 = POS1 - 1
WIN = 100

def softclip(a):
    if a.cigartuples is None: return 0
    return sum(l for op,l in a.cigartuples if op == 4)

def collect(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            a = pr.alignment
            qpos = pr.query_position
            rec = dict(base=None, bq=None, mapq=int(a.mapping_quality), rev=bool(a.is_reverse),
                       qpos=None, qlen=None, nm=None, soft=softclip(a),
                       start=int(a.reference_start), end=int(a.reference_end or -1),
                       dup=bool(a.is_duplicate), sec=bool(a.is_secondary), supp=bool(a.is_supplementary),
                       qcfail=bool(a.is_qcfail))
            if qpos is not None and a.query_sequence is not None:
                rec["base"] = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    rec["bq"] = int(a.query_qualities[qpos])
                rec["qpos"] = qpos
                rec["qlen"] = a.query_length or len(a.query_sequence)
                try: rec["nm"] = int(a.get_tag("NM"))
                except KeyError: pass
                rec["end_dist"] = min(qpos, rec["qlen"]-1-qpos)
            reads.append(rec)
    return reads

def primary(r): return not (r["dup"] or r["sec"] or r["supp"] or r["qcfail"])

# ---- fetch records at the site ----
def fetch_sample(op, name):
    bam = op()
    recs = collect(bam)
    prim = [r for r in recs if primary(r) and r["base"] is not None]
    ref_r = [r for r in prim if r["base"] == REF]
    alt_r = [r for r in prim if r["base"] == ALT]
    out = dict(sample=name, total=len(recs), primary=len(prim),
               ref=len(ref_r), alt=len(alt_r),
               alt_table=[dict(strand="+" if not r["rev"] else "-",
                               bq=r["bq"], mapq=r["mapq"], qpos=r["qpos"], qlen=r["qlen"],
                               end_dist=r["end_dist"], rel_from_start=(r["qpos"]/r["qlen"]) if r["qlen"] else None,
                               nm=r["nm"], soft=r["soft"], start=r["start"], end=r["end"])
                          for r in alt_r])
    for k in ("bq","nm"):
        vals = [r[k] for r in ref_r if r[k] is not None]
        out[f"ref_{k}_med"] = st.median(vals) if vals else None
    bam.close()
    return out

# ---- window mismatch spectrum: count mismatches by (read-obs, strand, cycle-band) ----
def window_spectrum(op, name):
    bam = op()
    lo, hi = POS0-win_lo, POS0+win_hi
    # pass 1: per-column consensus (proxy for reference base; mismatches are rare)
    cons = {}
    for col in bam.pileup(CHROM, lo, hi+1, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        cnt = Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail: continue
            qpos = pr.query_position
            if qpos is None or a.query_qualities is None: continue
            if int(a.query_qualities[qpos]) < 30: continue
            cnt[a.query_sequence[qpos].upper()] += 1
        if cnt:
            cons[col.reference_pos] = cnt.most_common(1)[0][0]
    counts = defaultdict(Counter)  # (base_pair, strand, band) -> mismatches, obs
    for col in bam.pileup(CHROM, lo, hi+1, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if p == POS0: continue  # skip the variant column itself
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail: continue
            if a.mapping_quality < 20: continue
            qpos = pr.query_position
            if qpos is None: continue
            if a.query_qualities is None: continue
            base = a.query_sequence[qpos].upper()
            ref = cons.get(p, "N")
            if ref == "N": continue
            bq = int(a.query_qualities[qpos])
            if bq < 20: continue
            cycle = qpos / (a.query_length or 1)
            band = "start15" if cycle < 0.15 else ("end15" if cycle > 0.85 else "mid")
            key = (f"{ref}>{base}", "+" if not a.is_reverse else "-")
            kk = (key, band)
            counts[kk]["obs"] += 1
            if base != ref:
                counts[kk]["mm"] += 1
    bam.close()
    # summarize C>T specifically
    res = {}
    for kk, c in counts.items():
        pair, strand = kk[0]; band = kk[1]
        if pair.endswith(">T"):
            refb = pair[0]
            res.setdefault((refb, strand, band), dict(obs=0, mm=0))
            res[(refb, strand, band)]["obs"] += c["obs"]
            res[(refb, strand, band)]["mm"] += c["mm"]
    return res

win_lo, win_hi = WIN, WIN

tumor_site = fetch_sample(bam_access.open_tumor, "tumor")
normal_site = fetch_sample(bam_access.open_normal, "normal")
tumor_spec = window_spectrum(bam_access.open_tumor, "tumor")
normal_spec = window_spectrum(bam_access.open_normal, "normal")

report = dict(variant_id="VAR0134", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
              site=dict(tumor=tumor_site, normal=normal_site),
              window_fwd_minus_T_errors=dict(
                  tumor={str(k): v for k, v in tumor_spec.items()},
                  normal={str(k): v for k, v in normal_spec.items()}),
              note="mismatch spectrum excludes variant column, MQ>=20, BQ>=20, primary reads only")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0134/evidence.json") as fh:
    base = json.load(fh)
base["custom_context"] = report
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0134/evidence.json", "w") as fh:
    json.dump(base, fh, indent=2)

# ---- console summary ----
print("SITE:")
for s in ("tumor","normal"):
    d = report["site"][s]
    print(f"  {s}: alt={d['alt']} ref={d['ref']} refNmMed={d['ref_nm_med']} refBqMed={d['ref_bq_med']}")
    for row in d["alt_table"]:
        print("    alt read:", row)
print("WINDOW +/-100bp mismatch spectrum (C>T and others ending in >T), by strand & cycle band:")
for s in ("tumor","normal"):
    print(f"  {s}:")
    for (k, v) in sorted(report["window_fwd_minus_T_errors"][s].items()):
        if v["obs"] >= 30:
            rate = v["mm"]/v["obs"]
            if v["mm"] > 0 or k[1] == "C":
                print(f"    {k}: mm={v['mm']}/obs={v['obs']} rate={rate:.4f}")