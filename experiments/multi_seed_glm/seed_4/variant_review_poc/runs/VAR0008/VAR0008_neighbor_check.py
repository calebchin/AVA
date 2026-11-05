"""VAR0008 supplementary features: neighbor-window error profile + alt-read tails.

Adds, for chr5:132982237 A>G:
  - per-position non-ref counts in a +/-10bp window for tumor and normal
  - for each alt read at the locus: where the variant sits relative to the read's
    5'/3' end given its strand, plus mate info and read length
Run: venv python VAR0008_neighbor_check.py   (writes neighbor_check.json)
"""
import json
import os
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr5", 132982237, "A", "G"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "neighbor_check.json")


def profile_position(p):
    """Consume a pileup column immediately (PileupColumn dies once iterated)."""
    counts = Counter()
    for pr in p.pileups:
        if pr.is_refskip or pr.is_del:
            continue
        counts[pr.alignment.query_sequence[pr.query_position].upper()] += 1
    ref = counts.most_common(1)[0][0]
    return counts, ref


def window_profile(handle, chrom, pos, window=10):
    """Non-ref allele counts per position in a +/-window around pos (1-based)."""
    prof = {}
    for p in handle.pileup(chrom, pos - window - 1, pos + window,
                           truncate=False, stepper="samtools",
                           min_base_quality=0, max_depth=10000):
        counts, ref = profile_position(p)
        prof[p.reference_pos + 1] = {
            "depth": sum(counts.values()),
            "nonref": sum(v for k, v in counts.items() if k != ref),
            "alt_G": counts.get("G", 0),
            "ref": ref,
        }
    return prof


def ref_base(pos0):
    r = open_tumor().get_reference_sequence()
    return r[pos0].upper()


def alt_read_detail(handle, chrom, pos0, ref, alt):
    rows = []
    for p in handle.pileup(chrom, pos0, pos0 + 1, truncate=False,
                           stepper="samtools", min_base_quality=0,
                           max_depth=10000):
        if p.reference_pos != pos0:
            continue  # truncate=False walks every covered column; keep the locus only
        for pr in p.pileups:
            if pr.is_refskip or pr.is_del:
                continue
            aln = pr.alignment
            base = aln.query_sequence[pr.query_position].upper()
            if base != alt:
                continue
            read_len = aln.query_length
            qp = pr.query_position
            dist_to_5p = qp if aln.is_reverse else read_len - 1 - qp
            dist_to_3p = read_len - 1 - qp if aln.is_reverse else qp
            rows.append({
                "qname": aln.query_name,
                "strand": "-" if aln.is_reverse else "+",
                "start": aln.reference_start + 1,
                "read_len": read_len,
                "bq_of_alt": aln.query_qualities[qp],
                "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                "mapq": aln.mapping_quality,
                "dist_to_5p": dist_to_5p,
                "dist_to_3p": dist_to_3p,
                "mate_start": (aln.next_reference_start + 1) if aln.next_reference_id >= 0 else None,
                "insert_size": aln.template_length,
            })
    return rows


def main():
    res = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}
    with open_tumor() as ht, open_normal() as hn:
        for name, h in (("tumor", ht), ("normal", hn)):
            res[name] = {
                "window_profile": window_profile(h, CHROM, POS),
                "alt_reads": alt_read_detail(h, CHROM, POS - 1, REF, ALT),
            }
    with open(OUT, "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()