#!/usr/bin/env python
"""Supplementary derived features for VAR0272 (written into evidence.json):
- full base composition at the site (tumor & normal)
- ref-read NM / BQ / MQ / end_dist stats (for comparison against alt reads)
- alt-read end_dist detail and ref_starts
- 10bp +/- neighborhood base-composition drift (context check)
"""
import json, statistics as st, sys, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

EVID = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0272/evidence.json"
CHROM, POS0 = "chr15", 94446506  # 1-based 94446507


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def fetch(bam):
    for attempt in range(1, 4):
        try:
            return list(bam.fetch(CHROM, POS0, POS0 + 1))
        except Exception as e:
            print(f"fetch attempt {attempt} failed: {e}", file=sys.stderr)
            time.sleep(10)
    raise RuntimeError("fetch failed after retries")


def site_stats(reads):
    comp = {}
    ref_like = []
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        pairs = aln.get_aligned_pairs(with_seq=False)
        if pairs and pairs[0] == (None, None):
            pairs = pairs[1:]
        qpos = None
        for qp, rp in pairs:
            if rp == POS0:
                qpos = qp
                break
            if rp > POS0:
                break
        if qpos is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[qpos].upper()
        comp[base] = comp.get(base, 0) + 1
        bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        qlen = aln.query_length or len(aln.query_sequence)
        ref_like.append(dict(base=base, bq=bq, nm=nm,
                             end_dist=min(qpos, qlen - 1 - qpos),
                             mapq=int(aln.mapq),
                             ref_start=int(aln.reference_start),
                             softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4)))
    return comp, ref_like


def neighborhood(bam, lo0, hi0):
    """count alt vs ref bases across a small window (context drift)."""
    for attempt in range(1, 4):
        try:
            reads = list(bam.fetch(CHROM, lo0, hi0))
            break
        except Exception as e:
            print(f"neighborhood fetch attempt {attempt} failed: {e}", file=sys.stderr)
            time.sleep(10)
    else:
        raise RuntimeError("neighborhood fetch failed")
    counts = {}
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        pairs = aln.get_aligned_pairs(with_seq=False)
        if pairs and pairs[0] == (None, None):
            pairs = pairs[1:]
        for qp, rp in pairs:
            if rp is None or not (lo0 <= rp < hi0):
                continue
            b = aln.query_sequence[qp].upper()
            k = (rp - POS0)
            d = counts.setdefault(k, {})
            d[b] = d.get(b, 0) + 1
    return {k: d for k, d in sorted(counts.items())}


def open_with_retry(opener, name):
    for attempt in range(1, 4):
        try:
            return opener()
        except Exception as e:
            print(f"[{name}] open attempt {attempt} failed: {e}", file=sys.stderr)
            time.sleep(10)
    raise RuntimeError(f"{name}: could not open")


with open(EVID) as fh:
    ev = json.load(fh)

bt = open_with_retry(bam_access.open_tumor, "tumor")
tumor_reads = fetch(bt)
t_comp, t_rlike = site_stats(tumor_reads)
t_ctx = neighborhood(bt, POS0 - 10, POS0 + 11)
bt.close()
bn = open_with_retry(bam_access.open_normal, "normal")
norm_reads = fetch(bn)
n_comp, n_rlike = site_stats(norm_reads)
n_ctx = neighborhood(bn, POS0 - 10, POS0 + 11)
bn.close()

ref_rl = [r for r in t_rlike if r["base"] == "G"]
alt_rl = [r for r in t_rlike if r["base"] == "A"]
extra = dict(
    tumor_base_composition=t_comp,
    normal_base_composition=n_comp,
    tumor_ref_read_stats=dict(
        nm=agg([r["nm"] for r in ref_rl]), bq=agg([r["bq"] for r in ref_rl]),
        mapq=agg([r["mapq"] for r in ref_rl]),
        nm_lt2=sum(1 for r in ref_rl if r["nm"] is not None and r["nm"] < 2),
        bq_lt20=sum(1 for r in ref_rl if r["bq"] is not None and r["bq"] < 20)),
    tumor_alt_read_stats=dict(
        end_dists=sorted(r["end_dist"] for r in alt_rl),
        ref_starts=sorted(set(r["ref_start"] for r in alt_rl if "ref_start" in r)),
        nm=agg([r["nm"] for r in alt_rl]), bq=agg([r["bq"] for r in alt_rl]),
        softclipped=sum(1 for r in alt_rl if r["softclip"] > 0),
        mapq_lt30=sum(1 for r in alt_rl if r["mapq"] < 30)),
    neighborhood_alt_counts=dict(
        tumor={k: v.get("A", 0) for k, v in t_ctx.items()},
        normal={k: v.get("A", 0) for k, v in n_ctx.items()}),
)
ev["derived"] = extra
with open(EVID, "w") as fh:
    json.dump(ev, fh, indent=2)

print("tumor comp:", t_comp, " normal comp:", n_comp)
print("tumor ref-read stats:", json.dumps(extra["tumor_ref_read_stats"]))
print("tumor alt end_dists:", extra["tumor_alt_read_stats"]["end_dists"])
print("tumor alt ref_starts:", extra["tumor_alt_read_stats"]["ref_starts"])
print("alt nm/bq:", json.dumps(extra["tumor_alt_read_stats"]))
print("neighborhood A-counts tumor:", extra["neighborhood_alt_counts"]["tumor"])
print("neighborhood A-counts normal:", extra["neighborhood_alt_counts"]["normal"])