"""Custom per-read context view for VAR0286 chr12:85701891 G>T.

Added features beyond the shared extractor (my own copy, run from workdir):
  - full list of mismatches (reference-position, ref->alt base, BQ) on every read
    overlapping the locus in tumor and normal, so we can see whether alt-carrying
    reads carry a mismatch pattern typical of misalignment/noise
  - local sequence context around the locus (reference bases +/- 10)
  - normal per-read mismatch profile at the locus for comparison
Only uses bam_access alignment handles; no labels, no annotations.
"""
import sys, json
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS0 = "chr12", 85701891 - 1
REF, ALT = "G", "T"

def mismatch_table(handle, label):
    out = []
    for r in handle.fetch(CHROM, POS0 - 60, POS0 + 60):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.mapping_quality == 0:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        quals = r.query_qualities
        ref = r.get_reference_sequence()
        muts = []
        for qp, rp, rb in r.get_aligned_pairs(matches_only=True, with_seq=True):
            # with_seq triples: (query_pos, reference_pos, ref_base)
            if rb is None or rp is None:
                continue
            rb = rb.upper()
            ab = seq[qp].upper() if (qp is not None and 0 <= qp < len(seq)) else None
            if ab is None or ab == rb:
                continue
            muts.append({
                "refpos": rp + 1,
                "off": rp - POS0,
                "ref": rb, "alt": ab,
                "bq": int(quals[qp]) if quals is not None else None,
            })
        our = [m for m in muts if m["off"] == 0]
        out.append({
            "qname": r.query_name,
            "start": r.reference_start + 1,
            "end": r.reference_end,
            "strand": "-" if r.is_reverse else "+",
            "mapq": int(r.mapping_quality),
            "cigar": r.cigarstring,
            "nm": int(r.get_tag("NM")) if r.has_tag("NM") else None,
            "is_dup": bool(r.is_duplicate),
            "len_at_locus": (our[0]["bq"] if our else None),
            "alt_here": (our[0]["alt"] if our else None),
            "mismatches": muts,
        })
    return out

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
tumor = mismatch_table(bt, "tumor")
normal = mismatch_table(bn, "normal")

# local reference context around locus: use one normal read's reference sequence
ctx = None
for r in bn.fetch(CHROM, POS0, POS0 + 1):
    refseq = r.get_reference_sequence()
    idx = POS0 - r.reference_start
    lo, hi = max(0, idx - 10), min(len(refseq), idx + 11)
    ctx = {"seq": refseq[lo:hi], "locus_index_in_seq": idx - lo}
    break

alt_reads = [d for d in tumor if d["alt_here"] == ALT]
ref_reads = [d for d in tumor if d["alt_here"] == REF]
other = [d for d in tumor if d["alt_here"] not in (REF, ALT)]

def summarize(rds):
    c = Counter()
    for d in rds:
        for m in d["mismatches"]:
            c[(m["off"], m["ref"] + ">" + m["alt"])] += 1
    return [{"off": k[0], "mut": k[1], "count": v} for k, v in sorted(c.items(), key=lambda x: -x[1])]

summary = {
    "variant_id": "VAR0286",
    "local_context_plus_strand": ctx,
    "tumor": {
        "n_reads": len(tumor),
        "alt_reads": alt_reads,
        "ref_mutation_profile_top": summarize(ref_reads)[:25],
        "n_alt_reads": len(alt_reads),
        "n_other": len(other),
        "other": other[:5],
    },
    "normal": {
        "n_reads": len(normal),
        "mismatch_profile_top": summarize(normal)[:25],
        "any_alt_here": sum(1 for d in normal if d["alt_here"] == ALT),
        "non_g_here": [{"qname": d["qname"], "base": d["alt_here"], "bq": d["len_at_locus"]} for d in normal if d["alt_here"] != REF][:10],
    },
}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0286/custom_context.json", "w") as f:
    json.dump(summary, f, indent=2)

# console digest
print("local ref context (10bp flank, locus=|):")
if ctx:
    s, i = ctx["seq"], ctx["locus_index_in_seq"]
    print("  " + s[:i] + "|" + s[i + 1:] + f"   (locus base must be complement on '-' reads)")
print(f"tumor reads: {len(tumor)}  alt(=T): {len(alt_reads)}  other-base: {len(other)}")
for d in alt_reads:
    ms = ", ".join(f'{m["ref"]}>{m["alt"]}@{m["off"]}(Q{m["bq"]})' for m in d["mismatches"])
    print(f"  ALT {d['qname']} {d['strand']} MQ{d['mapq']} NM{d['nm']} start{d['start']} mismatches: {ms}")
print("normal non-ref bases at locus:", summary["normal"]["non_g_here"])
print("tumor ref-read mismatch hotspots (off,mut,count):", summary["tumor"]["ref_mutation_profile_top"][:10])
print("normal mismatch hotspots:", summary["normal"]["mismatch_profile_top"][:10])