"""Custom context view for VAR0113 (chr2:44942471 G>A).
Copied/extended from the shared extractor (shared copy not modified).
Adds:
  - per-read mismatch map in a +/-40 bp window for tumor and normal
  - whether the alt position error occurs on other forward-strand reads
  - position-in-read profile of ALL mismatches (end-loading check)
  - fragment start overlap among forward-strand alt-supporting reads
"""
import sys, json, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 44942471
WIN = 40

def ref_seq_around(f, pos, win):
    # fetch from reads spanning the window, take most common base per column
    import collections
    cols = collections.defaultdict(collections.Counter)
    for r in f.fetch(CHROM, pos - win, pos + win):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True, with_seq=False):
            if pos - win <= rp < pos + win:
                cols[rp][r.query_sequence[qp].upper()] += 1
    out = {}
    for rp, c in cols.items():
        out[rp] = c.most_common(1)[0]
    return out

def profile(f, label):
    mism = []  # (read, strand, refpos, obsbase, bq, dist_to_near_end, startpos, mapq)
    reads_at_site = []
    for r in f.fetch(CHROM, POS - WIN, POS + WIN):
        if r.is_unmapped:
            continue
        pairs = r.get_aligned_pairs(matches_only=True)
        if not pairs:
            continue
        # read end distances (aligned read span only)
        span_start = pairs[0][1]; span_end = pairs[-1][1]
        readlen_span = span_end - span_start + 1
        for qp, rp in pairs:
            if rp is None:
                continue
            if not (POS - WIN <= rp < POS + WIN):
                continue
            obs = r.query_sequence[qp].upper()
            bq = r.query_qualities[qp]
            mism.append(dict(sample=label, qname=r.query_name, strand="+" if not r.is_reverse else "-",
                             refpos=rp, obs=obs, bq=int(bq), mapq=r.mapping_quality,
                             start=r.reference_start, dup=r.is_duplicate, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                             dist_end=min(rp - span_start, span_end - rp)))
    return mism

out = {"window": WIN, "locus": f"{CHROM}:{POS}"}
for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    with opener() as f:
        m = profile(f, label)
        base_errs = [x for x in m if x["refpos"] == POS]
        site_expected = "A"  # candidate alt
        site_errs = [x for x in base_errs if x["obs"] != "G"]
        other_errs = [x for x in m if x["refpos"] != POS and x["obs"] not in
                      ("A", "C", "G", "T")]  # placeholder, refined below
        # all mismatches = obs differs from column-consensus; approximate: report errors at POS plus
        # distribution of read-position distances for all non-reference-like events
        # column consensus approach:
        import collections
        colc = collections.defaultdict(collections.Counter)
        for x in m:
            colc[x["refpos"]][x["obs"]] += 1
        mismatch_events = []
        for x in m:
            c = colc[x["refpos"]]
            consensus, _ = c.most_common(1)[0]
            if x["obs"] != consensus:
                mismatch_events.append(x)
        at_site = [x for x in mismatch_events if x["refpos"] == POS and x["obs"] == "A"]
        out[label] = {
            "alt_supporting_reads": [{k: x[k] for k in ("qname","strand","bq","mapq","start","dup","nm","dist_end")} for x in at_site],
            "n_mismatch_events_window": len(mismatch_events),
            "mismatch_by_refpos": dict(sorted((str(p), dict(v)) for p, v in colc.items() if sum(1 for x in mismatch_events if x["refpos"]==p) > 0 and len(v) > 1)),
            "mismatch_dist_end_hist": dict(collections.Counter(x["dist_end"] for x in mismatch_events)),
            "mismatch_strand": dict(collections.Counter(x["strand"] for x in mismatch_events)),
            "alt_fwd_starts": sorted({x["start"] for x in at_site if x["strand"] == "+"}),
            "alt_any_starts": sorted({x["start"] for x in at_site}),
        }

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0113/VAR0113_custom_view.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str)[:6000])