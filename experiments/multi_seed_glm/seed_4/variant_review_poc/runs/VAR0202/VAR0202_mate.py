"""VAR0202 second custom test: do the mate reads of the T-supporting fragments
also show T at chr19:14419592? Same copy, run locally."""
import importlib.util, os, statistics, json
from collections import Counter

# Import my working-dir copy for consistency (extra_features already written once).
import pysam

spec = importlib.util.spec_from_file_location(
    "bam_access",
    "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts/bam_access.py")
bam_access = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bam_access)

ZPOS = 14419592 - 1
CHROM = "chr19"

fh = bam_access.open_tumor()
reads = list(fh.fetch(CHROM, ZPOS, ZPOS + 1))
name_to_read = {r.query_name: r for r in reads}
results = []
for r in reads:
    if r.is_secondary or r.is_supplementary:
        continue
    b, q = None, None
    for qp, rp in r.get_aligned_pairs():
        if rp == ZPOS:
            b = r.query_sequence[qp] if qp is not None else "DEL"
            q = r.query_qualities[qp] if qp is not None else None
            break
    if b != "T":
        continue
    # find mate's observation
    mate_obs = None
    if r.is_proper_pair:
        m = name_to_read.get(r.query_name)
        if m is None:
            try:
                m = fh.mate(r)
            except Exception:
                m = None
        if m is not None:
            # m may be the primary mate (m == r shouldn't happen since r is primary too),
            # fetch mate read region directly
            try:
                mates = list(fh.fetch(CHROM, m.reference_start, m.reference_end)) if (m.reference_start and m.reference_end) else []
            except Exception:
                mates = []
            for cand in mates:
                if cand.query_name == r.query_name and cand.reference_start == m.reference_start:
                    for qp, rp in cand.get_aligned_pairs():
                        if rp == ZPOS:
                            mate_obs = ((cand.query_sequence[qp], cand.query_qualities[qp]) if qp is not None else ("DEL", None))
                            break
                    break
    results.append({"frag_start": r.reference_start, "read_is_reverse": r.is_reverse, "mate_base": mate_obs})

out = {"n_alt_reads": len(results), "mate_results": results}
json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0202/mate_check.json", "w"), indent=2)
print(json.dumps(out, indent=2))