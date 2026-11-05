"""Custom per-read analysis for VAR0255 chr7:151467026 G>A.

Extra features beyond extract_pileup_features.py:
  1. mate-pair concordance: for each alt read, does its mate cover the locus and
     which base does the mate show (independent within-fragment confirmation)?
  2. per-alt-read MD/mismatch detail and read span geometry
  3. ref-read NM distribution for comparison
  4. read-end coordinate clustering of alt reads
  5. local sequence context (reference inferred from ref reads)
"""
import sys, os, json, collections

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal  # noqa: E402

import pysam

CHROM, POS, REF, ALT = "chr7", 151467026, "G", "A"
POS0 = POS - 1  # 0-based


def aligned_base_in(read, pos0):
    """Return (base, query_index) if pos0 is covered by read's aligned matches."""
    if read.reference_start <= pos0 < read.reference_end:
        for (qpos, rpos) in read.get_aligned_pairs(matches_only=True):
            if rpos == pos0:
                return read.query_sequence[qpos], qpos
    return None, None


def dist_to_end(read, pos0):
    """min distance (in reference-aligned read coords) from variant to read ends."""
    left = pos0 - read.reference_start
    right = read.reference_end - 1 - pos0
    return min(left, right), left, right


def analyze(sam, label):
    out = {}
    reg = sam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                     min_base_quality=0)
    for pile in reg:
        if pile.reference_pos != POS0:
            continue
        reads = pile.pileups
        alt_reads, ref_reads = [], []
        mates = []
        for pr in reads:
            r = pr.alignment
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            base, qoff = aligned_base_in(r, POS0)
            if base == ALT:
                alt_reads.append(r)
            elif base == REF:
                ref_reads.append(r)
        out["n_alt"] = len(alt_reads)
        out["n_ref"] = len(ref_reads)

        # --- alt read detail + mate check ---
        alt_detail = []
        fragment_names = set()
        for r in alt_reads:
            d_end, l, rt = dist_to_end(r, POS0)
            md = r.get_tag("MD") if r.has_tag("MD") else None
            detail = {
                "qname": r.query_name,
                "flag": r.flag,
                "strand": "-" if r.is_reverse else "+",
                "mapq": r.mapping_quality,
                "ref_start": r.reference_start + 1,
                "ref_end": r.reference_end,
                "read_len": r.query_length,
                "alt_query_index": None,
                "dist_to_nearest_end": d_end,
                "left_dist": l, "right_dist": rt,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "md": md,
                "bq_at_site": None,
            }
            base, qoff = aligned_base_in(r, POS0)
            if qoff is not None:
                detail["alt_query_index"] = qoff
                detail["bq_at_site"] = r.query_qualities[qoff]
            fragment_names.add(r.query_name)
            # mate
            try:
                mate = sam.mate(r)
                m = {"qname": r.query_name, "mate_unmapped": mate.is_unmapped,
                     "mate_reverse": mate.is_reverse}
                if not mate.is_unmapped and mate.reference_name == CHROM:
                    m["mate_ref_start"] = mate.reference_start + 1
                    m["mate_ref_end"] = mate.reference_end
                    mb, _ = aligned_base_in(mate, POS0)
                    m["mate_covers_site"] = mb is not None
                    m["mate_base"] = mb
                    md_end, ml, mr = dist_to_end(mate, POS0) if mb else (None, None, None)
                    m["mate_dist_to_end"] = md_end
                    m["mate_mapq"] = mate.mapping_quality
                    # mate bases at the nearby mismatch positions seen in alt reads
                    m["mate_bases_win"] = {p: aligned_base_in(mate, p)[0]
                                           for p in (POS0 - 9, POS0 - 6, POS0 - 4)}
                else:
                    m["mate_covers_site"] = False
                mates.append(m)
            except (ValueError, AttributeError):
                mates.append({"qname": r.query_name, "mate_error": True})
            alt_detail.append(detail)
        out["alt_detail"] = alt_detail
        out["mates"] = mates
        out["n_distinct_fragments"] = len(fragment_names)

        # mate concordance summary
        cov = [m for m in mates if m.get("mate_covers_site")]
        agree = [m for m in cov if m.get("mate_base") == ALT]
        dis = [m for m in cov if m.get("mate_base") not in (ALT, None)]
        out["mates_covering_site"] = len(cov)
        out["mates_agree_alt"] = len(agree)
        out["mates_disagree"] = len(dis)

        # --- NM comparison: ref reads ---
        ref_nm = [r.get_tag("NM") for r in ref_reads if r.has_tag("NM")]
        ref_nm.sort()
        if ref_nm:
            out["ref_nm_median"] = ref_nm[len(ref_nm)//2]
            out["ref_nm_mean"] = round(sum(ref_nm)/len(ref_nm), 2)
            out["ref_nm_frac_ge3"] = round(sum(1 for x in ref_nm if x >= 3)/len(ref_nm), 3)

        # --- context: consensus around site from ref reads (window +-10) ---
        w = 10
        ctx = {}
        for off in range(POS0 - w, POS0 + w + 1):
            counts = collections.Counter()
            for r in ref_reads[:60]:
                b, _ = aligned_base_in(r, off)
                if b:
                    counts[b] += 1
            if counts:
                ctx[off - POS0] = counts.most_common(1)[0][0]
        out["context_ref_plus"] = "".join(ctx.get(o, "?") for o in range(-w, 0))
        out["context_site"] = ctx.get(0, "?")
        out["context_ref_minus"] = "".join(ctx.get(o, "?") for o in range(1, w+1))

        # alt allele in reads that end near same coords: end clustering
        ends = sorted((r.reference_end) for r in alt_reads)
        starts = sorted((r.reference_start + 1) for r in alt_reads)
        out["alt_read_starts"] = starts
        out["alt_read_ends"] = ends
    return out


def main():
    res = {}
    for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
        sam = opener()
        try:
            res[label] = analyze(sam, label)
        finally:
            sam.close()
    outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")
    with open(outp, "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))
    print("saved:", outp)


if __name__ == "__main__":
    main()