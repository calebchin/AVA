"""VAR0245 custom context check (scratch, local copy only).

Adds features beyond the stock extractor:
 - the single alt read's full mismatch/BQ profile
 - local error burden: non-ref mismatches across tumor reads in +/-30bp window
 - whether mismatches cluster on the same read / same strand
 - reference base context at the locus (inferred from consensus of reads)
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr5", 83995990   # 1-based
OFF = POS - 1                   # 0-based
WIN = 30

out = {}

def profile(sample, fh):
    pileup = {}
    reads = []
    for col in fh.pileup(CHROM, OFF - WIN, OFF + WIN, truncate=True,
                         stepper="samtools", min_base_quality=0,
                         flag_filter=0, max_depth=10000, ignore_overlaps=False):
        piled = col.pileups
        rpos = col.reference_pos
        counts = {}
        for p in piled:
            if p.is_del or p.is_refskip:
                counts["-"] = counts.get("-", 0) + 1
                continue
            if p.alignment.is_secondary or p.alignment.is_supplementary:
                continue
            q = p.alignment.query_qualities[p.query_position] if p.query_position is not None else 0
            counts.setdefault(p.alignment.query_sequence[p.query_position], []).append(q)
        pileup[rpos] = counts
        if rpos == OFF:
            for p in piled:
                a = p.alignment
                reads.append({
                    "name": a.query_name,
                    "flag": a.flag,
                    "strand": "-" if a.is_reverse else "+",
                    "mapq": a.mapping_quality,
                    "start": a.reference_start + 1,
                    "length": a.query_length,
                    "nm": a.get_tag("NM") if a.has_tag("NM") else None,
                    "base": None if (p.is_del or p.is_refskip or p.query_position is None) else a.query_sequence[p.query_position],
                    "bq": None if (p.is_del or p.is_refskip or p.query_position is None) else a.query_qualities[p.query_position],
                    "mq_tag": a.get_tag("MQ") if a.has_tag("MQ") else None,
                })
    mismatches = []
    consensus = {}
    for rpos in range(OFF - WIN, OFF + WIN):
        c = pileup.get(rpos, {})
        tot = sum(len(v) for k, v in c.items() if k not in ("-",))
        if tot == 0:
            continue
        ref = max(((k, len(v)) for k, v in c.items() if k != "-"), key=lambda x: x[1])[0]
        consensus[rpos] = {"ref_consensus": ref, "depth": tot,
                           "mismatch_bases": {k: [len(v), round(sum(v)/len(v),1)] for k, v in c.items()
                                              if k not in ("-", ref) and len(v) > 0},
                           "dels": c.get("-", 0) and len(c["-"]) or 0}
        for b, qs in c.items():
            if b in ("-", ref):
                continue
            mismatches.append({"pos0": rpos, "pos1": rpos + 1, "base": b,
                               "n": len(qs), "mean_bq": round(sum(qs)/len(qs), 1)})
    out[sample] = {
        "consensus_window": {str(k+1): v for k, v in sorted(consensus.items())},
        "non_ref_mismatch_events": mismatches,
        "reads_at_site": sorted(reads, key=lambda r: (r["flag"], r["name"])),
    }

t = open_tumor(); profile("tumor", t); t.close()
n = open_normal(); profile("normal", n); n.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0245/context_check.json", "w") as f:
    json.dump(out, f, indent=1, default=str)

# quick console summary
print("BASE CONSENSUS +/-1bp:", {s: {p: v["ref_consensus"] for p, v in out[s]["consensus_window"].items() if abs(int(p) - POS) <= 2} for s in out})
for s in ("tumor", "normal"):
    ev = out[s]["non_ref_mismatch_events"]
    print(f"{s}: {len(ev)} non-ref mismatch events in +/-{WIN}bp:", json.dumps(ev))

alt_reads = [r for r in out["tumor"]["reads_at_site"] if r["base"] == "T"]
print("TUMOR alt reads:", json.dumps(alt_reads))