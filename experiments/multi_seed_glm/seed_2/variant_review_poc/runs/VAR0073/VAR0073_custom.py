"""Custom read-level view for VAR0073 chr15:70449440 T>G (extends the shared extractor).

Adds (all derived from the alignments via bam_access only):
  - reference context via MD tags / read consensus
  - NM distribution of REF reads vs ALT reads (is NM=3 background here?)
  - per-read mismatch signatures (MD-tag decode: read-relative mismatch positions)
    for ALT reads, to see whether alt reads share extra mismatches (misalignment)
  - minority-allele support at every primary-pileup position in +/-60 bp
    (local error-cluster / nearby-variant check)
Output: evidence_extra.json in this workdir.
"""
import json, os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr15", 70449440, "T", "G"
VPOS0 = POS - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json")


def md_mismatch_offsets(read):
    """Decode MD tag -> read-relative positions of substitutions and their ref bases."""
    if not read.has_tag("MD"):
        return None
    md = read.get_tag("MD")
    # read-relative offset of the variant base, via aligned pairs
    vq = None
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == VPOS0:
            vq = qp
            break
    if vq is None:
        return None
    rel_v = vq - read.reference_start if not read.is_reverse else read.reference_end - 1 - VPOS0
    subs = []  # (read-relative offset, ref_base_expected)
    i = 0
    num = ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
            i += 1
            continue
        if c == "^":
            j = i + 1
            while j < len(md) and not md[j].isdigit():
                j += 1
            i = j
            num = ""
            continue
        # mismatch letter(s), possibly preceded by a count (0 is often omitted)
        reps = int(num) if num else (0 if num == "" else 0)
        num = ""
        reps = 0 if reps == 0 else reps
        subs.append((rel_v if False else reps, c))
        i += 1
    return None  # full parser unused; positional decode below is simpler


def read_alt_mismatch_offsets(read):
    """List read-relative offsets of ALL substitutions from MD, relative to the variant base
    (returns list of signed offsets variant-relative, plus ref bases)."""
    if not read.has_tag("MD"):
        return []
    md = read.get_tag("MD")
    ref_start = read.reference_start
    # build refpos->offset map only where needed: decode MD into abs ref positions
    events = []  # (refpos, expected_ref_base)
    p = 0
    i, num = 0, ""
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        if c == "^":
            j = i + 1
            while j < len(md) and not md[j].isdigit():
                j += 1
            p += 0  # deletion consumes no aligned-query events; ref pos advanced implicitly
            i = j; num = ""
            continue
        n = int(num) if num else 0
        num = ""
        p += n
        events.append((p, c))
        p += 1
        i += 1
    # for the variant query offset we need alignment to ref coords
    subs = []
    for rp, rb in events:
        qp = None
        # cheap: only resolve offsets for events within 60bp of the variant
        if abs(rp - VPOS0) > 60:
            continue
        for q, r in read.get_aligned_pairs(matches_only=True):
            if r == rp:
                qp = q
                break
        if qp is None:
            continue
        rel = qp - read.reference_start if not read.is_reverse else read.query_length - 1 - qp
        subs.append({"offset_from_variant_readpos": (read.reference_start + (read.query_length - 1 - rel) if read.is_reverse else read.reference_start + rel) - VPOS0,
                     "ref_base": rb, "read_rel_offset": rel})
    return subs


def main():
    res = {"locus": f"{CHROM}:{POS}", "ref": REF, "alt": ALT}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()
        # consensus reference at variant base from pileup (sanity: REF expected)
        counts = collections.Counter()
        for read in bam.fetch(CHROM, VPOS0, VPOS0 + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            for q, r in read.get_aligned_pairs(matches_only=True):
                if r == VPOS0:
                    counts[read.query_sequence[q]] += 1
        # per-read detail at the variant position + NM of all reads
        alts, nm_ref_count = [], collections.Counter()
        for read in bam.fetch(CHROM, VPOS0, VPOS0 + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            qidx = None
            for q, r in read.get_aligned_pairs(matches_only=True):
                if r == VPOS0:
                    qidx = q
                    break
            if qidx is None:
                continue
            base = read.query_sequence[qidx]
            nm = read.get_tag("NM") if read.has_tag("NM") else None
            if base != REF:
                alts.append({
                    "name": read.query_name,
                    "strand": "-" if read.is_reverse else "+",
                    "bq": int(read.query_qualities[qidx]),
                    "mq": read.mapping_quality,
                    "nm": nm,
                    "refstart": read.reference_start,
                    "readlen": read.query_length,
                    "cigar": read.cigarstring,
                    "mismatches_near_variant": read_alt_mismatch_offsets(read),
                    "mate_refname": read.next_reference_name,
                    "mate_pos": read.next_reference_start,
                })
            else:
                nm_ref_count[nm] += 1
        # minority alleles across +/-60 bp primary pileup
        pl = collections.defaultdict(lambda: collections.defaultdict(list))
        for read in bam.fetch(CHROM, VPOS0 - 60, VPOS0 + 61):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            for q, r in read.get_aligned_pairs(matches_only=True):
                if r is not None and VPOS0 - 60 <= r < VPOS0 + 61:
                    pl[r][read.query_sequence[q]].append(
                        (int(read.query_qualities[q]), read.mapping_quality,
                         read.reference_start))
        nb = []
        for rp in range(VPOS0 - 60, VPOS0 + 61):
            bmap = pl.get(rp)
            if not bmap:
                continue
            top_b, rds = max(bmap.items(), key=lambda kv: len(kv[1]))
            tot = sum(len(v) for v in bmap.values())
            for b, reads2 in bmap.items():
                if b == top_b or len(reads2) == 0:
                    continue
                nb.append({"pos": rp + 1, "base": b, "count": len(reads2),
                           "depth": tot, "frac": round(len(reads2) / tot, 3),
                           "bqs": sorted(r[0] for r in reads2)[:5],
                           "mqs": sorted({r[1] for r in reads2})[:4],
                           "distinct_starts": len({r[2] for r in reads2})})
        res[name] = {
            "variant_base_pileup_consensus": dict(counts),
            "alt_reads_detail": alts,
            "ref_read_NM_histogram": dict(nm_ref_count),
            "minority_alleles_pm60bp": nb,
        }
        bam.close()
    with open(OUT, "w") as f:
        json.dump(res, f, indent=1, default=str)
    print("wrote", OUT)


if __name__ == "__main__":
    main()