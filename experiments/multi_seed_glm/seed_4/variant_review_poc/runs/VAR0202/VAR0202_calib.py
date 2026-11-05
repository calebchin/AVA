"""VAR0202 calibration: mismatch counts (+/-5bp around site) on REF reads, split
by strand, to compare with alt reads' 5-6 neighbor mismatches."""
import importlib.util, statistics, json

spec = importlib.util.spec_from_file_location(
    "bam_access",
    "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts/bam_access.py")
bam_access = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bam_access)

CHROM, ZPOS = "chr19", 14419592 - 1

def base_at(r, p0):
    for qp, rp in r.get_aligned_pairs():
        if rp == p0:
            return None if qp is None else r.query_sequence[qp]
    return None

for sample in ("tumor", "normal"):
    fh = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    reads = [r for r in fh.fetch(CHROM, ZPOS, ZPOS + 1)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]
    stats = {"G_fwd": [], "G_rev": [], "T_fwd": [], "T_rev": []}
    for r in reads:
        b = base_at(r, ZPOS)
        if b not in ("G", "T"):
            continue
        key = ("T" if b == "T" else "G") + ("_fwd" if not r.is_reverse else "_rev")
        nmm = 0
        for p0 in range(ZPOS - 5, ZPOS + 6):
            if p0 == ZPOS:
                continue
            bb = base_at(r, p0)
            if bb not in ("G", None):
                nmm += 1
        stats[key].append(nmm)
    summary = {k: {"n": len(v), "mean": round(statistics.mean(v), 2) if v else None,
                   "median": statistics.median(v) if v else None,
                   "le1": sum(1 for x in v if x <= 1),
                   "ge3": sum(1 for x in v if x >= 3)} for k, v in stats.items()}
    json.dump(summary, open(f"/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0202/mm_calib_{sample}.json", "w"), indent=2)
    print(sample, json.dumps(summary))