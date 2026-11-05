"""Custom context check for VAR0224 chr10:94000842 C>A.

Additional features beyond the shared extractor:
  1. Pileup base composition at the locus in tumor and normal.
  2. Per-read audit of all reads spanning the locus: NM distribution
     (neighbor-mismatch burden -> is this a clean single-base mismatch or a
     misaligned region?), MAPQ/dup flags, indels near the locus.
  3. Unique fragment/QNAME count supporting ALT (mate-pair overlap audit):
     9 alt reads -> how many independent molecules vs. duplicate stack.
  4. Per-alt-read base quality re-derivation.
"""
import sys
import json
import time
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS = "chr10", 94000842  # 1-based
REF, ALT = "C", "A"
P0 = POS - 1  # 0-based


def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        for attempt in range(2):
            try:
                bam = opener()
                # locus pileup composition
                comp = Counter()
                for col in bam.pileup(CHROM, P0, P0 + 1, truncate=True, stepper="nofilter"):
                    if col.reference_pos != P0:
                        continue
                    for pr in col.pileups:
                        if pr.is_del or pr.is_refskip or pr.query_position is None:
                            continue
                        seq = pr.alignment.query_sequence
                        if pr.query_position < len(seq):
                            comp[seq[pr.query_position].upper()] += 1

                # per-read audit across reads spanning the locus
                reads = {}
                for col in bam.pileup(CHROM, P0, P0 + 1, truncate=True, stepper="nofilter"):
                    if col.reference_pos != P0:
                        continue
                    for pr in col.pileups:
                        read = pr.alignment
                        if read.is_unmapped or read.is_secondary or read.is_supplementary:
                            continue
                        seq = read.query_sequence
                        alt_here = (not pr.is_del and not pr.is_refskip
                                    and pr.query_position is not None
                                    and pr.query_position < len(seq)
                                    and seq[pr.query_position].upper() == ALT)
                        bq_here = None
                        if alt_here and read.query_qualities is not None:
                            bq_here = int(read.query_qualities[pr.query_position])
                        reads.setdefault(read.query_name, []).append({
                            "alt": alt_here,
                            "bq": bq_here,
                            "strand": "-" if read.is_reverse else "+",
                            "mapq": read.mapping_quality,
                            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                            "dup": bool(read.is_duplicate),
                            "del": bool(pr.is_del),
                            "refskip": bool(pr.is_refskip),
                            "cigar": read.cigarstring,
                            "start": read.reference_start,
                            "mate_start": (read.next_reference_start
                                           if read.next_reference_id >= 0 else None),
                            "proper_pair": bool(read.is_proper_pair),
                        })

                # recompute per-molecule view: for each QNAME pick primary record
                alt_reads = []
                alt_qnames = set()
                for qn, recs in reads.items():
                    main_rec = recs[0]
                    if main_rec["del"] or main_rec["refskip"]:
                        continue
                    if main_rec["alt"]:
                        alt_qnames.add(qn)
                        alt_reads.append({"qname": qn, **main_rec})

                nmd = Counter(str(rr["nm"]) for rr in (v[0] for v in reads.values()))
                cig_ok = Counter(
                    ("no-indel" if (("I" not in rr["cigar"]) and ("D" not in rr["cigar"])) else "has-indel")
                    for rr in (v[0] for v in reads.values()))

                alt_frag_starts = Counter((r["start"], r["strand"]) for r in alt_reads)
                out[name] = {
                    "pileup_bases": dict(comp),
                    "reads_spanning_locus": len(reads),
                    "alt_reads_primary": len(alt_reads),
                    "alt_unique_qnames": len(alt_qnames),
                    "alt_unique_fragment_starts_strand": len(alt_frag_starts),
                    "alt_nm_dist": dict(Counter(str(r["nm"]) for r in alt_reads)),
                    "alt_cigar_with_indel": sum(1 for r in alt_reads if "I" in r["cigar"] or "D" in r["cigar"]),
                    "alt_bqs": [r["bq"] for r in alt_reads],
                    "alt_duplicate": sum(1 for r in alt_reads if r["dup"]),
                    "all_read_nm_dist": dict(nmd),
                    "all_read_cigar": dict(cig_ok),
                    "all_read_duplicate": sum(1 for v in reads.values() if v[0]["dup"]),
                    "alt_table": alt_reads,
                }
                bam.close()
                break
            except Exception as e:  # noqa: BLE001
                if attempt == 1:
                    raise
                time.sleep(3)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()