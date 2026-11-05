#!/usr/bin/env python
"""VAR0100 pass 4: end-clustering / read-end error-rate analysis, both samples."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr16", 4764292
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0100"
W = 40

def window_reads(bam):
    """All reads overlapping window; per covered position record base."""
    recs = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment
            qp = pr.query_position
            if qp is None or a.query_sequence is None:
                continue
            qlen = a.query_length or len(a.query_sequence)
            key = (a.query_name, int(a.reference_start), int(a.reference_end), bool(a.is_reverse),
                   "r1" if a.is_read1 else ("r2" if a.is_read2 else "?"), int(a.mapping_quality))
            recs.setdefault(key, {})[p] = (a.query_sequence[qp].upper(),
                                           int(a.query_qualities[qp]) if a.query_qualities else None,
                                           qp, qlen)
    return recs

results = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    t = window_reads(bam)
    bam.close()
    # consensus per position
    cons = {}
    for p in range(POS0 - W, POS0 + W + 1):
        c = collections.Counter(b for r in t.values() for b, q, qp, ql in (v for v in [r.get(p)] if v) if b in "ACGT")
        cons[p] = c.most_common(1)[0][0] if c else None
    # 1) reads at the site: base vs (enddist, end coord, strand, mate)
    site = []
    for key, v in t.items():
        if POS0 in v:
            b, q, qp, qlen = v[POS0]
            dR = qlen - 1 - qp
            site.append(dict(base=b, bq=q, dL=qp, dR=dR, strand="R" if key[3] else "F",
                             mate=key[4], ref_end=key[2], ref_start=key[1], mapq=key[5]))
    # 2) mismatches vs consensus within window, categorized by distance-from-3'-end
    mm_bins = collections.Counter()
    total_cov_bins = collections.Counter()
    by_read_mm = collections.Counter()
    for key, v in t.items():
        for p, (b, q, qp, qlen) in v.items():
            if p == POS0:
                continue
            consb = cons.get(p)
            if consb is None or b not in "ACGT":
                continue
            dR = qlen - 1 - qp
            bino = ("<8" if dR < 8 else "8-29" if dR < 30 else ">=30")
            total_cov_bins[bino] += 1
            if b != consb:
                mm_bins[bino] += 1
                by_read_mm[key] += 1
    # 3) strand composition of reads ending at exactly 4764299 among site reads
    ends99 = [s for s in site if s["ref_end"] == POS0 + 7]
    results[tag] = dict(
        n_reads_site=len(site),
        site_reads=sorted(site, key=lambda s: (s["base"], s["dR"])),
        reads_ending_at_4764299=[{k: s[k] for k in ("base", "bq", "dR", "strand", "mate", "mapq", "ref_start")} for s in ends99],
        site_reads_by_end_coord=dict(collections.Counter(s["ref_end"] for s in site)),
        ref_dR_distribution=dict(sorted(collections.Counter(s["dR"] for s in site if s["base"] != "G").items())),
        mismatch_rate_by_dR=dict((k, dict(mm=mm_bins[k], cov=total_cov_bins[k],
                                          rate=round(mm_bins[k] / total_cov_bins[k], 4) if total_cov_bins[k] else None))
                                 for k in (">=30", "8-29", "<8") if total_cov_bins[k]),
        reads_with_mm={f"{k[0]}|{k[1]}|{k[2]}|{k[3]}": v for k, v in by_read_mm.items()},
    )
    # G errors observed anywhere in window (excluding site) among reads
    gerr = []
    for key, v in t.items():
        for p, (b, q, qp, qlen) in v.items():
            if b == "G" and cons.get(p) not in ("G",) and p != POS0:
                gerr.append((p - POS0, "R" if key[3] else "F", qlen - 1 - qp, q))
    results[tag]["possible_G_mismatches_away_from_site"] = gerr

with open(f"{OUT}/extra_diag4.json", "w") as fh:
    json.dump(results, fh, indent=1)

for tag in ("tumor", "normal"):
    r = results[tag]
    print(f"===== {tag} =====")
    print("reads at site:", r["n_reads_site"])
    print("site reads by ref_end (top):", dict(sorted(r["site_reads_by_end_coord"].items(),
                                                      key=lambda kv: -kv[1])[:8]))
    print("ref-read dR distribution:", r["ref_dR_distribution"])
    print("reads ending at 4764299:", json.dumps(r["reads_ending_at_4764299"]))
    print("mismatch rate by dR bins:", r["mismatch_rate_by_dR"])
    print("reads with >0 mismatch in window:", len(r["reads_with_mm"]), dict(list(r["reads_with_mm"].items())[:15]))
    print("possible G mismatches away from site (off,strand,dR,bq):", r["possible_G_mismatches_away_from_site"])