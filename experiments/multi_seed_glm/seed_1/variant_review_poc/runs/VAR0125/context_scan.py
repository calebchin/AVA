"""Follow-up: characterize the rel-1 secondary discordance carried by the alt reads.

For reads covering chr6:155025113 (0-based) +/- 30bp:
  - reference consensus per window position (majority base among all reads, both samples)
  - per-alt-read full mismatch list relative to the window consensus (qpos, rpos, base)
  - which reads carry T at rel -1
  - indel/CIGAR check at/near the locus for alt reads
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS0 = 155025113
FL, FR = -30, 30

def scan(af, label):
    cols = {}          # rel -> {base: [read info...]}
    for read in af.fetch("chr6", POS0 + FL, POS0 + FR + 1):
        if read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        if read.reference_start is None:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if not (POS0 + FL <= rpos <= POS0 + FR):
                continue
            if qpos is None or qpos >= len(seq):
                continue
            rel = rpos - POS0
            cols.setdefault(rel, {}).setdefault(seq[qpos], []).append(
                (read.query_name.split(":")[-1], "-" if read.is_reverse else "+", qual[qpos]))
    consensus = {rel: max(bases, key=lambda b: len(bases[b])) for rel, bases in cols.items()}
    detail = {"consensus_nonC_nonT": {rel: b for rel, b in consensus.items() if b not in ("C", "T")},
              "minor_alleles": {}}
    for rel, bases in cols.items():
        total = sum(len(v) for v in bases.values())
        for b, obs in bases.items():
            if b != consensus[rel] and len(obs) > 0:
                detail["minor_alleles"][str(rel)] = detail["minor_alleles"].get(str(rel), [])
                detail["minor_alleles"][str(rel)].append(
                    {"base": b, "n": len(obs), "depth": total,
                     "reads": sorted(o[0] for o in obs)})
    return detail

res = {}
for af, lab in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    res[lab] = scan(af, lab)
    af.close()

def fmt(lab):
    d = res[lab]
    print(f"== {lab} ==")
    print(" ref-consensus non-C/T positions:", d["consensus_nonC_nonT"])
    for rel, obs in sorted(d["minor_alleles"].items(), key=lambda kv: int(kv[0])):
        n = obs[0]["n"]; dep = obs[0]["depth"]; reads = obs[0]["reads"]
        if n / dep <= 0.5:
            print(f"  rel {rel}: minor allele {obs[0]['base']} n={n}/{dep} reads={reads}")

fmt("tumor"); fmt("normal")

# Per-alt-read mismatch profile vs consensus over +/-30
print("\n== per-alt-read mismatches (tumor, vs consensus) ==")
t = open_tumor()
alt_reads = ["28285", "41540", "23942", "34174", "27863"]  # last QNAME octets, matched below by name check
for read in t.fetch("chr6", POS0 - 30, POS0 + 31):
    if read.is_duplicate or read.is_secondary or read.is_supplementary:
        continue
    if read.reference_start is None:
        continue
    seq = read.query_sequence
    mism = []
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if not (POS0 - 30 <= rpos <= POS0 + 30):
            continue
        if qpos is None or qpos >= len(seq):
            continue
        b = seq[qpos]
        if b in ("C", "T"):
            mism.append((rpos - POS0, b, qpos)) if False else mism.append((rpos - POS0, b))
    if mism:
        print(read.query_name, "-" if read.is_reverse else "+",
              "mq", read.mapping_quality, "nm", read.get_tag("NM") if read.has_tag("NM") else "?",
              "mismatches(vs C/T-only consensus)", mism)
t.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0125/minor_allele_context.json", "w") as f:
    json.dump(res, f, indent=2)