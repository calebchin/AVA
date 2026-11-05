"""VAR0250 round 2: (1) consensus context from ref reads, (2) full mismatch maps of
alt reads vs consensus, (3) mate support for the 4 alt fragments."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr14", 22192342, "A", "C"
p0 = POS - 1
left, right = p0 - 60, p0 + 61  # 0-based half-open

res = {"context": {}, "alt_read_detail": [], "mate_check": []}

# ---- 1. consensus sequence from ref reads (both samples) ----
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    cols = collections.defaultdict(list)
    for rd in fh.fetch(CHROM, left, right):
        if rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
            continue
        for qp, qs in rd.get_aligned_pairs(matches_only=True, with_seq=False):
            if left <= qp < right:
                cols[qp].append((rd.query_sequence[qs], rd.query_qualities[qs], rd.mapping_quality))
    cons = ""
    for qp in sorted(cols):
        # weight by MQ>=40 and BQ
        counts = collections.Counter()
        for b, q, mq in cols[qp]:
            counts[b] += (2 if mq >= 40 else 1) * (1 if q >= 20 else 0.2)
        tot = sum(counts.values())
        b, c = counts.most_common(1)[0]
        f = c / tot
        cons.append if False else None
        cons = cons + b
        if f < 0.9:
            res["context"].setdefault(name, []).append(
                {"pos": qp + 1, "base": b, "frac": round(f, 2), "depth": tot})
    res["context"][name + "_consensus"] = cons

consensus = res["context"].get("tumor_consensus", "")
cstart = left
cmap = {qp: i for i, qp in enumerate(range(left, right))}

# ---- 2. mismatch maps for alt reads + mates ----
fh = open_tumor()
mism_summary = collections.Counter()
for rd in fh.fetch(CHROM, p0, p0 + 1):
    if rd.is_secondary or rd.is_supplementary or rd.is_unmapped:
        continue
    b = rd.query_sequence[rd.get_forward_qualities().index(rd.get_forward_qualities()[0])] if False else None
    pairs = dict((qp, qs) for qp, qs in rd.get_aligned_pairs(matches_only=True))
    qs0 = pairs.get(p0)
    if qs0 is None:
        continue
    base_here = rd.query_sequence[qs0]
    tag = "ALT" if base_here == ALT else ("REF" if base_here == REF else "OTHER")
    # collect mismatches vs tumor consensus across the whole +/-60 context
    mism = []
    for qp, qs in rd.get_aligned_pairs(matches_only=True):
        if p0 - 40 <= qp <= p0 + 40 and qp in cmap:
            try:
                cons_b = consensus[cmap[qp]]
            except IndexError:
                continue
            rb = rd.query_sequence[qs]
            if rb != cons_b and cons_b != "":
                q = rd.query_qualities[qs]
                mism.append(f"{cons_b}>{rb}@{qp+1}(bq{q})")
    bq_here = rd.query_qualities[qs0]
    detail = {"tag": tag, "read": rd.query_name, "flag": rd.flag,
              "strand": "-" if rd.is_reverse else "+",
              "mapq": rd.mapping_quality,
              "base_here": base_here, "bq_here": bq_here,
              "nm": rd.get_tag("NM") if rd.has_tag("NM") else None,
              "start_1based": rd.reference_start + 1,
              "read_len": rd.query_length,
              "dist_to_end": (rd.infer_query_length() and rd.reference_end) and
                             {True: qs0, False: (rd.query_length - 1 - qs0)}[
                                 (qs0 if False else (qs0 < (rd.query_length or 0) / 2))],
              "mismatches_80bp": mism,
              "mate_is_reverse": rd.mate_is_reverse,
              "mate_start": rd.next_reference_start + 1 if rd.next_reference_start > 0 else None}
    # mate check: fetch mate region and see if mate also covers p0 and its base there
    if rd.next_reference_start >= 0:
        try:
            covered_mate_alt = 0
            for m in fh.fetch(CHROM, rd.next_reference_start, rd.next_reference_start + 1):
                if m.query_name == rd.query_name and m.is_read2 != rd.is_read2 and not m.is_secondary:
                    mp = dict((qp, qs) for qp, qs in m.get_aligned_pairs(matches_only=True))
                    if p0 in mp:
                        mb = m.query_sequence[mp[p0]]
                        detail["mate_base_at_locus"] = mb
                        detail["mate_bq"] = m.query_qualities[mp[p0]]
                        detail["mate_mapq"] = m.mapping_quality
        except ValueError:
            pass
    if tag == "ALT":
        res["alt_read_detail"].append(detail)
    else:
        mism_summary[str(mism)] += 1

res["ref_read_mismatch_patterns_top"] = mism_summary.most_common(6)
print(json.dumps(res, indent=1, default=str))