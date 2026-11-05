# Custom supplementary view for VAR0168 (modified copy context):
# base counts at pos and +-3bp neighborhood, plus per-read base/BQ/string at the locus.
import sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 78567403, "T", "C"  # POS is 1-based

out = {"window_base_counts": {}, "per_read_at_pos": {}}
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    # pileup over a small window (0-based start = POS-4, stop = POS+3)
    win_counts = {}
    for pl in fh.pileup(CHROM, POS - 4, POS + 3, truncate=True, stepper="nofilter"):
        refpos1 = pl.reference_pos + 1
        c = Counter()
        pile = pl.pileups() if callable(pl.pileups) else pl.pileups
        for read in pile:
            if read.is_del or read.is_refskip:
                c["-"] += 1
                continue
            b = read.alignment.query_sequence[read.query_position]
            q = read.alignment.query_qualities[read.query_position]
            c[b] += 1
        win_counts[refpos1] = dict(c)
    out["window_base_counts"][name] = win_counts

    # per-read detail at exact pos
    rows = []
    for pl in fh.pileup(CHROM, POS - 1, POS, truncate=True, stepper="nofilter"):
        if pl.reference_pos + 1 != POS:
            continue
        pile = pl.pileups() if callable(pl.pileups) else pl.pileups
        for read in pile:
            if read.is_del or read.is_refskip:
                rows.append({"qname": read.alignment.query_name, "base": "-",
                             "bq": None, "mq": read.alignment.mapping_quality,
                             "flags": read.alignment.flag})
                continue
            rows.append({"qname": read.alignment.query_name,
                         "base": read.alignment.query_sequence[read.query_position],
                         "bq": read.alignment.query_qualities[read.query_position],
                         "mq": read.alignment.mapping_quality,
                         "flags": read.alignment.flag})
    out["per_read_at_pos"][name] = rows
    fh.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0168/custom_view.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out["window_base_counts"], indent=0))
print("n rows tumor/normal:", len(out["per_read_at_pos"]["tumor"]), len(out["per_read_at_pos"]["normal"]))