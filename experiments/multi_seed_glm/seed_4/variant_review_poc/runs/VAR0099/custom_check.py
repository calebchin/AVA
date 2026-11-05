import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 25862916, "T", "A"  # 0-based for pysam
out = {}

def inspect(sample_name, fh):
    recs = []
    for r in fh.fetch(CHROM, POS, POS + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        gp = r.get_reference_positions()
        qpos = POS - gp[0] if gp and gp[0] <= POS < gp[-1] + 1 else None
        base = None
        bq = None
        if qpos is not None and qpos < len(r.query_sequence):
            base = r.query_sequence[qpos]
            bq = r.query_qualities[qpos] if r.query_qualities is not None else None
        recs.append({
            "qname": r.query_name,
            "flag_is_read1": r.is_read1,
            "is_reverse": r.is_reverse,
            "mate_reverse": r.mate_is_reverse if not r.mate_is_unmapped else None,
            "base": base,
            "bq": None if bq is None else int(bq),
            "start": r.reference_start,
            "end": r.reference_end,
            "cigar": r.cigarstring,
            "dup": r.is_duplicate,
        })
    alts = [x for x in recs if x["base"] == ALT]
    refs = [x for x in recs if x["base"] == REF]
    return {"alt": alts, "ref_n": len(refs), "n_primary": len(recs)}

out["tumor"] = inspect("tumor", open_tumor())
out["normal"] = inspect("normal", open_normal())

# sequence context around the locus in read data: gather 10bp around variant from
# alt reads' query sequences to look for local homopolymer/repeat
ctx = []
for x in out["tumor"]["alt"]:
    recs = None
print("ALT reads (tumor):", json.dumps(out["tumor"]["alt"], indent=1))
print("NORMAL alt count:", len(out["normal"]["alt"]), "n_primary:", out["normal"]["n_primary"])
print("tumor ref_n:", out["tumor"]["ref_n"], "n_primary:", out["tumor"]["n_primary"])
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0099/custom_flags.json", "w") as f:
    json.dump(out, f, indent=1)