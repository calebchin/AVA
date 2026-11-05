"""Custom derived checks for VAR0318 (chr14:83401569 G>T), tumor+normal.

Adds to the shared extractor output:
  - duplicate-family info for reads sharing the alt read's start point
  - number of other mismatches carried by the alt read across its span
  - mean BQ profile of the alt read (is Q11 locus-specific or read-wide?)
"""
import sys, os, json, statistics, time

def retry(fn, tries=6, delay=8.0):
    last = None
    for i in range(tries):
        try:
            return fn()
        except Exception as e:
            last = e
            print(f"retry {i+1}: {e}", file=sys.stderr)
            time.sleep(delay)
    raise last

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402
import pysam  # noqa: F401

chrom, pos, ref, alt = "chr14", 83401569, "G", "T"
pos0 = pos - 1

out = {"tumor": {}, "normal": {}}

bt = open_tumor()
bn = open_normal()

for name, bam in (("tumor", bt), ("normal", bn)):
    fam = {}          # ref_start -> list of reads covering pos0
    alt_bq_profile = None
    other_mismatch = None
    seqs_at_pos = []
    def scan():
        rows = []
        for r in retry(lambda: list(bam.fetch(chrom, pos0, pos0 + 1))):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            idx = None
            refs = r.get_reference_positions()
            for i, p in enumerate(refs):
                if p == pos0:
                    idx = i
                    break
            if idx is None:
                continue
            st = r.reference_start
            rows.append({ "ref_start": st,
                "qname": r.query_name, "base": r.query_sequence[idx],
                "bq": r.query_qualities[idx], "dup": r.is_duplicate,
                "mate_rev": r.mate_is_reverse if r.is_proper_pair else None,
                "mean_bq_all": round(sum(r.query_qualities) / len(r.query_qualities), 1),
                "nm": r.get_tag("NM") if r.has_tag("NM") else None})
        return rows
    rows = retry(scan)
    for row in rows:
        seqs_at_pos.append(row["base"])
        fam.setdefault(row["ref_start"], []).append(row)
    out[name]["family_by_start"] = fam
    out[name]["n_frag_starts"] = len(fam)
    out[name]["alt_fraction"] = (seqs_at_pos.count(alt) / len(seqs_at_pos)) if seqs_at_pos else None

bt.close(); bn.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0318/custom_check.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))