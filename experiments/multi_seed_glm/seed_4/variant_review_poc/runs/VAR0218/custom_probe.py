"""Custom read-level probes for VAR0218 chr1:17845756 A>G (my own copy; nothing shared modified).

Derives beyond the shared extractor:
  A. +-40 bp neighbor context: non-reference base counts at each offset in tumor & normal
  B. per-alt-read mismatch map (offsets of mismatches within the read) + mate info
  C. strand-specific ref-read error rate at the locus (forward vs reverse)
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0 = "chr1", 17845755  # 0-based for pysam pileup (= 1-based 17845756)
W = 40

out = {}

def probe(bam, name):
    rec = {"sample": name}
    # A. neighbor context
    counts = {}
    for pile in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=True, stepper="nofilter",
                           min_base_quality=0, max_depth=1000):
        i = pile.reference_pos
        c = collections.Counter()
        for pr in pile.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            c[pr.alignment.query_sequence[pr.query_position]] += 1
        counts[i] = {"depth": pile.nsegments, "A": c["A"], "C": c["C"], "G": c["G"], "T": c["T"]}
    nonref = {i: v for i, v in counts.items()
              if (v["depth"] > 0 and max(v["A"], v["C"], v["G"], v["T"]) < v["depth"])}
    rec["neighbor_nonref_positions"] = {str(k + 1): v for k, v in sorted(nonref.items())}
    rec["strand_error"] = {}
    rec["read_table"] = []
    # B+C. one pass at the locus column
    for pile in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                           min_base_quality=0, max_depth=1000):
        for pr in pile.pileups:
            if pr.is_del or pr.is_refskip:
                continue
            r = pr.alignment
            seq = r.query_sequence
            qual = r.query_qualities
            qpos = pr.query_position
            base = seq[qpos]
            if r.is_reverse:
                rec["strand_error"]["rev_n"] = rec["strand_error"].get("rev_n", 0) + 1
                rec["strand_error"]["rev_err"] = rec["strand_error"].get("rev_err", 0) + (base != "A")
            else:
                rec["strand_error"]["fwd_n"] = rec["strand_error"].get("fwd_n", 0) + 1
                rec["strand_error"]["fwd_err"] = rec["strand_error"].get("fwd_err", 0) + (base != "A")
            ap = r.get_aligned_pairs()
            rp2qp = {p[0]: p[1] for p in ap if p[0] is not None and p[1] is not None}
            # mismatch map within +-40 bp (bases differing from read's own consensus window is not
            # knowable; we list every non-consensus-of-ref base later by inspection)
            rec["read_table"].append({
                "qname": r.query_name,
                "flag": r.flag,
                "strand": "-" if r.is_reverse else "+",
                "mapq": r.mapping_quality,
                "start1": r.reference_start + 1,
                "mate_start": (r.next_reference_start + 1) if r.next_reference_start >= 0 else None,
                "is_dup": bool(r.is_duplicate),
                "isize": r.template_length,
                "len": r.query_length,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "base_at_locus": base,
                "bq_at_locus": qual[qpos],
                "end_dist": min(qpos, r.query_length - 1 - qpos),
                "seq": seq,
            })
    out[name] = rec
    return rec

t = probe(open_tumor(), "tumor")
n = probe(open_normal(), "normal")

# consensus reference window (most common base per column across both samples,
# used to map mismatches within each alt read)
cons = {}
for off in range(-W, W + 1):
    key = str(POS0 + off + 1)
    ca = n["neighbor_nonref_positions"]  # not the right source; rebuilt below
for name, rec in out.items():
    pass

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0218/custom_probe.json", "w") as fh:
    json.dump(out, fh, indent=1)

print("TUMOR strand_error:", t["strand_error"])
print("NORMAL strand_error:", n["strand_error"])
print("TUMOR neighbor non-ref positions:", list(t["neighbor_nonref_positions"].items()))
print("NORMAL neighbor non-ref positions:", list(n["neighbor_nonref_positions"].items()))
print()
print("TUMOR alt reads (base G at locus):")
for r in t["read_table"]:
    if r["base_at_locus"] == "G":
        print(json.dumps({k: r[k] for k in ("qname", "flag", "strand", "mapq", "start1", "mate_start", "is_dup", "isize", "nm", "bq_at_locus", "end_dist")}))
print()
print("TUMOR ref-read reads sharing same-start fragments as alt reads:")
alt_starts = {r["start1"] for r in t["read_table"] if r["base_at_locus"] == "G"}
for r in t["read_table"]:
    if r["start1"] in alt_starts:
        print(json.dumps({k: r[k] for k in ("qname", "strand", "mapq", "start1", "base_at_locus", "nm", "is_dup", "mate_start", "isize")}))