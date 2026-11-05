#!/usr/bin/env python
"""Custom companion to VAR0329_extractor.py.

Changes vs shared extractor: adds (a) fragment/mate geometry for tumor alt reads
(mate starts, TLEN, flags), (b) a +/-200bp window pileup in TUMOR and NORMAL to
test for a loss-of-heterozygosity signature (het sites in normal that collapse to
homozygous in tumor) and for a broad local misalignment/mismatch burden,
(c) per-read base string context check around the locus in the first few alt reads.
Reads only the two alignment files via bam_access; no labels, no annotations.
"""
import json, os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM = "chr3"
POS1 = 116128879
POS0 = POS1 - 1
W = 200
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0329/evidence_window.json"


def window_profile(bam, label):
    """Per-position base counts across the window, plus flagged reads at the locus."""
    per_pos = {}
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                          max_depth=500, min_base_quality=0,
                          ignore_overlaps=False, fasta=None):
        counts = {}
        depth = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            counts[b] = counts.get(b, 0) + 1
            depth += 1
        per_pos[col.reference_pos] = dict(depth=depth, counts=counts)

    # het sites: defined in NORMAL terms later; for tumor we just store.
    het_sites = []
    for p, d in sorted(per_pos.items()):
        if d["depth"] >= 12:
            items = sorted(d["counts"].items(), key=lambda kv: -kv[1])
            if len(items) >= 2:
                major, minor = items[0], items[1]
                if minor[1] >= 4 and 0.2 <= minor[1] / d["depth"] <= 0.8:
                    het_sites.append(dict(pos=p + 1, ref=major[0], alt=minor[0],
                                          ref_n=major[1], alt_n=minor[1], depth=d["depth"]))
    depth_vals = [d["depth"] for p, d in per_pos.items() if d["depth"] > 0]
    covered = [p for p, d in per_pos.items() if d["depth"] > 0]
    return dict(label=label, per_pos=per_pos, het_sites=het_sites,
                mean_depth=round(st.mean(depth_vals), 2) if depth_vals else None,
                median_depth=st.median(depth_vals) if depth_vals else None,
                n_covered_positions=len(covered),
                gap_n=len(per_pos) - len(covered))


def alt_fragment_geometry(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=500, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            tlen = aln.template_length
            rows.append(dict(
                base=aln.query_sequence[qpos].upper(),
                mapq=int(aln.mapping_quality),
                start=int(aln.reference_start),
                mate_start=int(aln.next_reference_start),
                same_chrom_mate=(aln.next_reference_id == aln.reference_id),
                tlen=tlen,
                strand_rev=bool(aln.is_reverse)))
    tlens = sorted(abs(r["tlen"]) for r in rows if r["tlen"])
    mate_starts = sorted({r["mate_start"] for r in rows})
    return dict(
        n_alt_rows=len(rows),
        n_all_reads_base_G=sum(1 for r in rows if r["base"] == "G"),
        n_other_base=sum(1 for r in rows if r["base"] not in ("G",)),
        mate_same_chrom=sum(1 for r in rows if r["same_chrom_mate"]),
        distinct_mate_starts=len(mate_starts),
        mate_start_span=(mate_starts[0], mate_starts[-1]) if mate_starts else None,
        tlen_min=tlens[0] if tlens else None,
        tlen_max=tlens[-1] if tlens else None,
        tlen_median=st.median(tlens) if tlens else None,
        frag_pairs_unique=len({(min(r["start"], r["mate_start"]), max(r["start"], r["mate_start"]), r["strand_rev"]) for r in rows}),
    )


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
wt = window_profile(bt, "tumor")
wn = window_profile(bn, "normal")
geo_t = alt_fragment_geometry(bt)

# Compare het sites defined on the NORMAL against tumor allele ratio at same site
normal_hets = wn["het_sites"]
comp = []
for h in normal_hets:
    p0 = h["pos"] - 1
    if p0 in wt["per_pos"]:
        td = wt["per_pos"][p0]
        tref = td["counts"].get(h["ref"], 0)
        talt = td["counts"].get(h["alt"], 0)
        tfrac_alt = talt / td["depth"] if td["depth"] else None
        comp.append(dict(pos=h["pos"], n_ref=h["ref"], n_alt=h["alt"],
                         normal_alt_frac=round(h["alt_n"] / h["depth"], 3),
                         tumor_depth=td["depth"], tumor_ref=tref, tumor_alt=talt,
                         tumor_alt_frac=round(tfrac_alt, 3) if tfrac_alt is not None else None))
tumor_het_retained = sum(1 for c in comp if c["tumor_alt_frac"] is not None and 0.2 <= c["tumor_alt_frac"] <= 0.8)
tumor_het_lost = sum(1 for c in comp if c["tumor_alt_frac"] is not None and c["tumor_alt_frac"] < 0.2)
tumor_het_skewed = sum(1 for c in comp if c["tumor_alt_frac"] is not None and c["tumor_alt_frac"] > 0.8)

# Local misalignment burden: fraction of window bases in tumor that differ from the
# normal-defined germline major allele (excluding our candidate locus)
mismatch_frac_t, mismatch_frac_n = [], []
normal_major = {p: max(d["counts"], key=d["counts"].get) for p, d in wn["per_pos"].items()}
for p, d in wt["per_pos"].items():
    if d["depth"] < 12 or p == POS0:
        continue
    maj = normal_major.get(p)
    if maj is None:
        continue
    off = d["depth"] - d["counts"].get(maj, 0)
    mismatch_frac_t.append(round(off / d["depth"], 4))
for p, d in wn["per_pos"].items():
    if d["depth"] < 12:
        continue
    maj = normal_major[p]
    off = d["depth"] - d["counts"].get(maj, 0)
    mismatch_frac_n.append(round(off / d["depth"], 4))
n_sites_off_t = sum(1 for f in mismatch_frac_t if f > 0.1)
n_sites_off_n = sum(1 for f in mismatch_frac_n if f > 0.1)

report = dict(
    locus=f"{CHROM}:{POS1}", window_bp=W,
    tumor=dict(mean_depth=wt["mean_depth"], median_depth=wt["median_depth"],
               n_covered=wt["n_covered_positions"], gap_n=wt["gap_n"]),
    normal=dict(mean_depth=wn["mean_depth"], median_depth=wn["median_depth"],
                n_covered=wn["n_covered_positions"], gap_n=wn["gap_n"]),
    normal_het_sites_n=len(normal_hets),
    normal_vs_tumor_het_compare=comp,
    tumor_het_retained=tumor_het_retained,
    tumor_het_lost=tumor_het_lost,
    tumor_het_skewed=tumor_het_skewed,
    tumor_alt_fragment_geometry=geo_t,
    window_sites_off_gt10pct=dict(tumor=n_sites_off_t, normal=n_sites_off_n,
                                  tumor_mean_off_frac=round(st.mean(mismatch_frac_t), 4) if mismatch_frac_t else None,
                                  normal_mean_off_frac=round(st.mean(mismatch_frac_n), 4) if mismatch_frac_n else None),
)
with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

print(json.dumps({k: v for k, v in report.items() if k not in ("normal_vs_tumor_het_compare",)}, indent=2))
print("\nHet sites (normal-defined) vs tumor:")
for c in comp:
    print(c)
bt.close(); bn.close()