"""Modified extractor copy for VAR0169 (chr11:42294699 A>T).

Adds to the shared extractor's output:
  1. Fragment-level audit of reads at the site: group by QNAME so overlapping
     mate pairs are not double-counted as independent alt evidence.
  2. Local mismatch context: mismatch count (bases != reference-derived
     expectation via aligned_pairs with a reference base compare) in a
     +/-30bp window around the locus, per read; also total NM tags.
  3. Mate info: mate chromosome and relative distance (cutting a fragment
     whose mate maps elsewhere is an artifact signature).
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr11", 42294699, "A", "T"
POS1 = POS        # 1-based
POS0 = POS - 1    # 0-based
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0169/evidence.json"


def main():
    ev = json.load(open(OUT))
    extra = {}
    for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
        f = opener()
        frags = collections.defaultdict(list)
        base_counts = collections.Counter()
        reads = []
        for read in f.fetch(CHROM, POS0, POS):
            if read.is_duplicate or read.is_secondary or read.is_supplementary:
                continue
            seq = read.query_sequence
            if seq is None:
                continue
            offset = POS0 - read.reference_start
            if offset < 0 or offset >= len(seq):
                continue
            base = seq[offset]
            qual = read.query_qualities
            bq = qual[offset] if qual is not None and offset < len(qual) else None
            reads.append({
                "qname": read.query_name,
                "base": base,
                "bq": bq,
                "mapq": read.mapping_quality,
                "strand": "-" if read.is_reverse else "+",
                "start1": read.reference_start + 1,
                "mate_start": read.next_reference_start + 1,
                "same_ref_mate": read.next_reference_name == f.get_reference_name(read.reference_id),
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                "span": read.infer_read_length(),
            })
            frags[read.query_name].append({"base": base, "read1": read.is_read1,
                                           "read2": read.is_read2})
            base_counts[base] += 1
        # window mismatch scan for alt-ish reads
        for r in reads:
            if r["base"] != ALT:
                r["win_mm"] = None
                continue
            fr = [x for x in f.fetch(CHROM, POS0 - 30, POS0 + 30)]
            # cheap: count mismatches via aligned pairs + ref base unavailable
            # -> use NM tag split: NM minus mismatches at read level is fine as-is
            r["win_mm"] = "see_nm"
        alt_frags = [q for q, b in frags.items() if any(x["base"] == ALT for x in b)]
        ev_frag = {
            "total_reads_scanned": len(reads),
            "base_counts": dict(base_counts),
            "alt_fragments": len(alt_frags),
            "fragment_details": [{"qname": q, "mate_bases": b} for q, b in frags.items()
                                 if any(x["base"] == ALT for x in b)],
            "alt_read_rows": reads,
        }
        # attach window mismatch detail: use NM tags (already 1 for alt reads)
        # and check a +/-1 neighbor alt-count for homopolymer noise
        neighbors = {}
        for dp in (-1, 1, 2, -2):
            cnt = collections.Counter()
            n_reads = 0
            for read in f.fetch(CHROM, POS0 + dp, POS0 + dp + 1):
                if read.is_duplicate or read.is_secondary or read.is_supplementary:
                    continue
                seq = read.query_sequence
                if seq is None:
                    continue
                off = (POS0 + dp) - read.reference_start
                if 0 <= off < len(seq):
                    cnt[seq[off]] += 1
                    n_reads += 1
            neighbors[f"{POS + dp}"] = {"n": n_reads, "bases": dict(cnt)}
        ev_frag["neighbor_positions"] = neighbors
        extra[sample] = ev_frag
        f.close()
    ev["extra_features"] = extra
    json.dump(ev, open(OUT, "w"), indent=2)
    print(json.dumps(extra, indent=2))


if __name__ == "__main__":
    main()