"""Pass 3 for VAR0237: localize mismatches of alt reads vs ref-read consensus
within the +/-60bp window; check whether alt reads coincide with the discordant
populations at 29359263 (14 T) and 29359286 (22 C). Also same check for normal.
"""
import sys, json
from collections import defaultdict, Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr20", 29359345, "G", "T"
POS0 = POS - 1
W = 60
KEYS = (29359263, POS, 29359286)

out = {}
for bam, label in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    # first pass: window consensus
    counts = defaultdict(Counter)
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is not None and aln.query_sequence is not None:
                counts[col.reference_pos][aln.query_sequence[pr.query_position].upper()] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in counts.items() if c}

    # second pass: per-read bases and mismatches in window
    read_mm = {}
    key_bases = defaultdict(dict)
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            name = aln.query_name
            b = aln.query_sequence[pr.query_position].upper()
            p = col.reference_pos
            if p in consensus:
                if name not in read_mm:
                    read_mm[name] = dict(rev=aln.is_reverse, mapq=aln.mapping_quality,
                                         start=aln.reference_start, at_site=None, mm={})
                if b != consensus[p]:
                    read_mm[name]["mm"][p + 1] = b + "vs" + consensus[p]
            if p in KEYS and name in read_mm:
                read_mm[name]["at_site" if p == POS0 else f"pos{p+1}"] = b
        # note: at_site handled after

    # classify reads at the site
    site_classes = {"alt": [], "ref": [], "na": []}
    for name, rec in read_mm.items():
        base = rec.get("at_site") or rec.get(f"pos{POS}")
        if base is None:
            continue
        site_classes["alt" if base == ALT else "ref"].append((name, rec))
    # normal has no alt at site; keep ref only

    sample = {}
    for cls in site_classes:
        rows = site_classes[cls][:8] if cls == "ref" else site_classes[cls]
        sample[cls] = dict(n=len(site_classes[cls]),
                           rows=[dict(name=n, mapq=r["mapq"], rev=r["rev"],
                                      pos263=r.get(f"pos{KEYS[0]}"),
                                      pos286=r.get(f"pos{KEYS[2]}"),
                                      mm_sorted=sorted(r["mm"].items())) for n, r in rows])
    out[label] = dict(consensus={str(k): v for k, v in consensus.items()}, site=sample)
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0237/custom_checks3.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

for label in ("tumor", "normal"):
    s = out[label]["site"]
    print(f"===== {label.upper()} =====")
    for cls in ("alt", "ref"):
        d = s.get(cls)
        if not d:
            continue
        print(f"-- {cls} ({d['n']}) --")
        for row in d["rows"]:
            mm = row.pop("mm_sorted")
            print(row, "| mismatches:", mm)