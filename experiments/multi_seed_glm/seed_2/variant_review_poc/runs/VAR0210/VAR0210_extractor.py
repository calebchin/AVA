"""Custom extra views for VAR0210 chr12:85701892 C>T.

Copy of shared extractor's data-access approach (bam_access), computing:
  1. per-read detail for ALL reads at the site (strand, BQ, MAPQ, NM, start, mate info)
  2. +/-50bp window mismatch profile: non-ref base counts by (sample, strand, BQ bin)
     to test whether the C>T alt calls sit inside a broader forward-strand error patch
No caller info, no labels, no network beyond the bam_access helper.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr12", 85701892, "C", "T"  # 1-based
ZERO = POS - 1
WIN = 50

def read_detail(bam, sample):
    out = []
    for r in bam.fetch(CHROM, ZERO, POS):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        bq = None
        base = None
        cols = ([(b, a) for a, b in r.get_aligned_pairs(matches_only=True)])  # helper yields (query,ref): swap to (ref,query)
        for c, q in cols:
            if c == ZERO:
                bq = qual[q] if q is not None else None
                base = seq[q] if q is not None else None
        out.append({
            "sample": sample,
            "strand": "+" if not r.is_reverse else "-",
            "base": base,
            "bq": bq,
            "mapq": r.mapping_quality,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "start": r.reference_start + 1,
            "end_dist": min(POS - r.reference_start, r.reference_end - ZERO) if r.reference_end else None,
            "mate_diff": (abs(r.template_length) - 1) if r.is_proper_pair else None,
        })
    return out

def window_profile(bam, sample):
    """Consensus-based mismatch profile in +/-WIN bp: build majority base per window
    position across ALL reads, then count non-consensus calls per (strand, BQ tier)."""
    lo, hi = ZERO - WIN, POS + WIN
    per_pos = collections.defaultdict(collections.Counter)   # refpos -> {base: count}
    per_read = []                                            # (read, {refpos: (base,bq)})
    for r in bam.fetch(CHROM, lo, hi):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        obs = {}
        for c, q in [(b, a) for a, b in r.get_aligned_pairs(matches_only=True)]:  # swap (query,ref)->(ref,query)
            if c is not None and q is not None and lo <= c < hi:
                obs[c] = (seq[q], qual[q])
                per_pos[c][seq[q]] += 1
        if obs:
            per_read.append((r, obs))
    cons = {p: cnt.most_common(1)[0][0] for p, cnt in per_pos.items()}
    mism_by = collections.defaultdict(collections.Counter)
    tot_by = collections.Counter()
    for r, obs in per_read:
        strand = "+" if not r.is_reverse else "-"
        tier = "lt20" if any(b is not None and b < 20 for _, b in (obs.get(ZERO) or (None, None),)) else "ge20"
        for c, (b, bq) in obs.items():
            if c == ZERO or b == cons.get(c):
                continue
            mism_by[(strand, tier)][(c - ZERO, b, cons.get(c))] += 1
        tot_by[(strand, tier)] += 1
    return {"window_reads": {f"{s}/{t}": v for (s, t), v in tot_by.items()},
            "mismatches_by_group": {f"{s}/{t}": {"count": sum(v.values()),
                                                 "positions": {f"offset{p}_read{b}_vs_{c}": n for (p, b, c), n in v.items()}} for (s, t), v in mism_by.items()}}

t = open_tumor(); n = open_normal()
site_reads = read_detail(t, "tumor") + read_detail(n, "normal")
t.close(); n.close()

tumor_site = [rd for rd in site_reads if rd["sample"] == "tumor"]
# context: base+BQ at the site for tumor, grouped by strand and BQ tier
by_strand = collections.defaultdict(collections.Counter)
for rd in tumor_site:
    tier = "lt20" if (rd["bq"] is not None and rd["bq"] < 20) else "ge20"
    by_strand[rd["strand"]][f"{rd['base']}/{tier}"] += 1
tt = open_tumor()
wp = window_profile(tt, "tumor")
tt.close()
nn = open_normal()
wp_n = window_profile(nn, "normal")
nn.close()
out = {
    "site_per_read": sorted(tumor_site, key=lambda x: (x["strand"], x["start"])),
    "tumor_base_by_strand_bqtier": {k: dict(v) for k, v in by_strand.items()},
    "normal_alt_at_site": sum(1 for rd in site_reads if rd["sample"] == "normal" and rd["base"] == "T"),
    "tumor_window_mismatch_profile": wp,
    "normal_window_mismatch_profile": wp_n,
}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0210/extra_views.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out["tumor_base_by_strand_bqtier"], indent=2))
print("normal alt at site:", out["normal_alt_at_site"])
print("n site reads tumor:", sum(1 for rd in site_reads if rd["sample"] == "tumor"))
print("tumor window:", json.dumps(out["tumor_window_mismatch_profile"], indent=1)[:2500])
print("normal window:", json.dumps(out["normal_window_mismatch_profile"], indent=1)[:1200])