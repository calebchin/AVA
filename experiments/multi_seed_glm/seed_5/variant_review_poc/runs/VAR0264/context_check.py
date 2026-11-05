"""VAR0264 supplemental context features (custom; my copy of the extractor + shared bam_access).
No reference FASTA is exposed by this access layer, so the +/-10bp neighborhood scan uses a
depth-based consensus (majority primary-call) at each nearby position as the reference proxy.
Adds:
 1. Whole-read NM distribution for ref-vs-alt tumor reads (misalignment check).
 2. Identity of the single 'other' base read at the locus.
 3. Neighboring deviant-base counts within +/-10bp (is the locus an isolated low-level
    event or part of a cluster of near-end/context artifacts?).
 4. Per-alt-read consensus-mismatch count in the +/-30bp window (excluding the locus).
"""
import sys, json, collections, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr12", 53949
POS0 = POS - 1


def collect(handle, label):
    start, end = POS0 - 30, POS0 + 31
    reads = list(handle.fetch(CHROM, start, end))
    # per-position base counts among primary non-dup reads
    counts = collections.defaultdict(lambda: collections.Counter())
    for read in reads:
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        refpos = read.get_reference_positions(full_length=True)
        for i, rp in enumerate(refpos):
            if rp is not None and start <= rp < end:
                counts[rp][read.query_sequence[i].upper()] += 1
    consensus = {rp: c.most_common(1)[0][0] for rp, c in counts.items()}

    ref_reads, alt_reads, other_detail = [], [], []
    for read in reads:
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        refpos = read.get_reference_positions(full_length=True)
        idx0 = POS0 - read.reference_start
        base = read.query_sequence[idx0].upper() if 0 <= idx0 < len(refpos) and refpos[idx0] == POS0 else None
        rec = {"start": read.reference_start, "strand": "-" if read.is_reverse else "+",
               "mapq": read.mapping_quality,
               "nm": read.get_tag("NM") if read.has_tag("NM") else None}
        if base is None:
            continue
        # consensus mismatches in window excluding the locus
        wm = 0
        for i, rp in enumerate(refpos):
            if rp is None or rp == POS0 or not (start <= rp < end):
                continue
            if read.query_sequence[i].upper() != consensus.get(rp):
                wm += 1
        rec["window_mism"] = wm
        if base == "A":
            ref_reads.append(rec)
        elif base == "G":
            alt_reads.append(rec)
        else:
            other_detail.append({"base": base, "bq": read.query_qualities[idx0], **rec})
    neigh = {}
    for rp in range(start, end):
        if rp == POS0 or rp not in counts:
            continue
        c = counts[rp]
        total = sum(c.values())
        dev = total - c[consensus[rp]]
        if dev:
            neigh[rp + 1] = {"consensus": consensus[rp], "deviant_reads": dev, "total": total}
    out = {
        "n_ref": len(ref_reads), "n_alt": len(alt_reads),
        "nm_ref_med": statistics.median([r["nm"] for r in ref_reads]) if ref_reads else None,
        "nm_ref_mean": round(sum(r["nm"] for r in ref_reads) / len(ref_reads), 2) if ref_reads else None,
        "nm_ref_max": max(r["nm"] for r in ref_reads) if ref_reads else None,
        "nm_alt_med": statistics.median([r["nm"] for r in alt_reads]) if alt_reads else None,
        "nm_alt_mean": round(sum(r["nm"] for r in alt_reads) / len(alt_reads), 2) if alt_reads else None,
        "window_mism_alt_med": statistics.median([r["window_mism"] for r in alt_reads]) if alt_reads else None,
        "window_mism_alt_mean": round(sum(r["window_mism"] for r in alt_reads) / len(alt_reads), 2) if alt_reads else None,
        "window_mism_alt_max": max(r["window_mism"] for r in alt_reads) if alt_reads else None,
        "other_at_locus": other_detail,
        "neighborhood_deviant_positions_within_10bp": {str(k): v for k, v in sorted(neigh.items())},
    }
    print(json.dumps({label: out}, indent=1), file=sys.stderr)
    return out


def main():
    out = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        fh = opener()
        out[label] = collect(fh, label)
        fh.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0264/context_features.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote context_features.json", file=sys.stderr)


if __name__ == "__main__":
    main()