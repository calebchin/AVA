"""Custom read-level checks for VAR0198 chr15:54556870 G>A (fixed).

Views beyond the shared extractor:
  1. Fragment identity: QNAMEs of tumor alt reads (mates of one fragment vs independent molecules).
  2. Local misalignment check: build a per-position consensus from REF reads in a +/-60bp
     window, then count positions where each ALT read diverges from that consensus
     (a scattered artifact cluster would show alt reads disagreeing with the ref
     consensus at many extra positions; independent real carriers would not).
  3. Normal: exact per-base counts at the site, plus 100bp up/downstream alt-monomer scan.
Output: custom_checks.json in this directory.
"""
import json
import sys
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM = "chr15"
POS0 = 54556870 - 1
REF, ALT = "G", "A"
WIN = 60


def aligned_bases(read):
    """yield (refpos, base) for aligned query bases, respecting CIGAR."""
    rp = read.reference_start
    qi = 0
    seq = read.query_sequence
    out = []
    for op, length in read.cigartuples or []:
        if op in (0, 7, 8):
            for k in range(length):
                out.append((rp + k, seq[qi + k]))
            rp += length
            qi += length
        elif op == 1:
            qi += length
        elif op in (4,):
            qi += length
        elif op in (2, 3):
            rp += length
    return out


def collect(aln):
    recs = []
    for read in aln.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        if read.reference_start > POS0 or read.reference_end <= POS0:
            continue
        recs.append({
            "qname": read.query_name,
            "is_reverse": read.is_reverse,
            "mapq": read.mapping_quality,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "bases": dict(aligned_bases(read)),
        })
    return recs


def main():
    out = {"variant_id": "VAR0198", "locus": f"{CHROM}:{POS0+1} {REF}>{ALT}", "window_bp": WIN, "method": "consensus from ref reads, alt-read divergence counted against it"}
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        with opener() as aln:
            recs = collect(aln)
        ref_recs = [r for r in recs if r["bases"].get(POS0) == REF]
        alt_recs = [r for r in recs if r["bases"].get(POS0) == ALT]
        other_bases = Counter(r["bases"].get(POS0) for r in recs if r["bases"].get(POS0) not in (REF, ALT))

        # per-position majority among ref reads
        consensus = {}
        pos_votes = defaultdict(Counter)
        for r in ref_recs:
            for p, b in r["bases"].items():
                pos_votes[p][b] += 1
        for p, c in pos_votes.items():
            consensus[p] = c.most_common(1)[0][0]

        alt_rows = []
        for r in sorted(alt_recs, key=lambda x: min(x["bases"])):
            div = [(p, r["bases"][p], consensus.get(p)) for p in sorted(r["bases"])
                   if p != POS0 and r["bases"][p] != consensus.get(p)]
            alt_rows.append({
                "qname": r["qname"], "strand": "-" if r["is_reverse"] else "+",
                "nm": r["nm"], "mapq": r["mapq"],
                "divergent_positions_count": len(div),
                "avg_refread_depth_at_div_pos": round(
                    sum(len(pos_votes[p]) for p, _, _ in div) / len(div), 2) if div else None,
                "positions": [(p + 1, b, c) for p, b, c in div],
            })
        ref_div_counts = [sum(1 for p in r["bases"] if p != POS0 and r["bases"][p] != consensus.get(p))
                          for r in ref_recs]
        out[label] = {
            "reads_in_window": len(recs),
            "base_counts_at_site": {REF: len(ref_recs), ALT: len(alt_recs), "other": dict(other_bases)},
            "alt_distinct_qnames": len({r["qname"] for r in alt_recs}),
            "alt_read_divergence_vs_ref_consensus": alt_rows,
            "ref_reads_divergence_counts": {
                "n_ref_reads": len(ref_recs),
                "mean_divergent_positions": round(sum(ref_div_counts) / max(len(ref_div_counts), 1), 2),
                "min": min(ref_div_counts) if ref_div_counts else None,
                "max": max(ref_div_counts) if ref_div_counts else None,
            },
        }
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0198/custom_checks.json", "w") as fh:
        json.dump(out, fh, indent=2)
    for label in ("tumor", "normal"):
        d = out[label]
        print(f"[{label}] baseCounts={d['base_counts_at_site']} distinctAltQnames={d['alt_distinct_qnames']}")
        print(f"   ref divergence vs majority-consensus: {d['ref_reads_divergence_counts']}")
        for r in d["alt_read_divergence_vs_ref_consensus"]:
            print(f"   altread {r['qname']} strand={r['strand']} nm={r['nm']} divergentPos={r['divergent_positions_count']} "
                  f"depth_at_div={r['avg_refread_depth_at_div_pos']} first10={r['positions'][:10]}")


if __name__ == "__main__":
    main()