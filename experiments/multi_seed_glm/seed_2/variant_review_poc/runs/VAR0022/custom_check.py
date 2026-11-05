"""Custom derived features for VAR0022 (my modified copy work; extractor copy unmodified).

1. Local-context scan: in a +/-30 bp window around chr11:115457796, build the
   read-consensus per position from tumor primary reads and count, per ALT read,
   how many OTHER positions (besides the variant itself) deviate from consensus
   -> detects locally-misaligned alt reads (mismatch stacking).
2. Per-alt-read mate info (mate start / proper pair) to check fragment pairing.
"""
import json, sys, os
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr11", 115457796, "G", "A"
S0 = POS1 - 1
W = 30
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0022/custom_features.json"

def scan(bam):
    reads = {}  # name -> per-read info
    for col in bam.pileup(CHROM, S0 - W, S0 + W + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else -1
            rid = aln.query_name
            r = reads.setdefault(rid, dict(name=rid, ref_start=int(aln.reference_start),
                                           is_rev=bool(aln.is_reverse),
                                           mate_start=None, mapq=int(aln.mapping_quality),
                                           bases={}))
            try:
                r["mate_start"] = int(aln.next_reference_start)
            except (ValueError, TypeError):
                pass
            if bq >= 30:  # high-quality bases only for consensus/diff counting
                r["bases"][col.reference_pos] = (base, bq)
    # consensus per position
    from collections import Counter
    consensus = {}
    for r in reads.values():
        for p, (b, _) in r["bases"].items():
            consensus.setdefault(p, Counter())[b] += 1
    for p in list(consensus):
        c = consensus[p]
        consensus[p] = c.most_common(1)[0]
    # per-read deviations from consensus in window (excluding variant position itself)
    dev = {}
    for rid, r in reads.items():
        ds = []
        for p, (b, _) in r["bases"].items():
            if p == S0 or p not in consensus:
                continue
            cb = consensus[p][0]
            if b != cb:
                ds.append((p - S0, b, cb))
        dev[rid] = ds
    alt_reads = {rid: r for rid, r in reads.items()
                 if r["bases"].get(S0, ("",))[0] == ALT}
    ref_reads_n = sum(1 for r in reads.values() if r["bases"].get(S0, ("",))[0] == REF)
    out = {
        "window": [POS1 - W, POS1 + W],
        "n_reads_with_variant_pos": len(reads),
        "ref_reads": ref_reads_n,
        "alt_reads": len(alt_reads),
        "alt_read_detail": [
            {"name": rid[:14], "ref_start": r["ref_start"], "is_rev": r["is_rev"],
             "mate_start": r["mate_start"], "mapq": r["mapq"],
             "n_other_deviations": len(dev[rid]), "other_devs": dev[rid][:10]}
            for rid, r in sorted(alt_reads.items())
        ],
        "n_alt_reads_with_extra_deviations": sum(1 for rid in alt_reads if dev[rid]),
        "max_other_deviations_per_alt_read": max((len(dev[rid]) for rid in alt_reads), default=None),
        "mean_other_deviations_per_ref_read": (round(sum(len(dev[r.__class__ and rid]) for rid, r in reads.items() if r["bases"].get(S0, ("",))[0] == REF) / max(ref_reads_n, 1), 3)),
    }
    return out

result = {"tumor": scan(bam_access.open_tumor()), "normal": scan(bam_access.open_normal())}
with open(OUT, "w") as f:
    json.dump(result, f, indent=2)
t = result["tumor"]
print("TUMOR window: ref=%d alt=%d ; alt reads with extra deviations=%d ; max extra dev per alt read=%s"
      % (t["ref_reads"], t["alt_reads"], t["n_alt_reads_with_extra_deviations"], t["max_other_deviations_per_alt_read"]))
for d in t["alt_read_detail"]:
    print("  alt", d["name"], "start", d["ref_start"], "rev" if d["is_rev"] else "fwd",
          "mate_start", d["mate_start"], "extra_devs", d["n_other_deviations"], d["other_devs"])
n = result["normal"]
print("NORMAL window: ref=%d alt=%d ; alt reads with extra deviations=%d" %
      (n["ref_reads"], n["alt_reads"], n["n_alt_reads_with_extra_deviations"]))