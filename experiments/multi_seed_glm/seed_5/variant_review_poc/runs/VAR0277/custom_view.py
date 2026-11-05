"""Custom read-level views for VAR0277 chr5:84428650 A>G, to supplement the shared extractor."""
import sys, statistics, collections
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr5", 84428649, "A", "G"  # 0-based POS
VPOS = 84428650  # 1-based

def analyze(fh, name):
    print(f"===== {name} =====")
    pileup = fh.pileup(CHROM, POS, POS + 1, truncate=True, stepper="nofilter",
                       min_base_quality=0, max_depth=100000)
    col = next(iter(pileup), None)
    if col is None:
        print("no pileup"); return
    reads = col.pileups
    alt_recs, ref_recs, other_recs = [], [], []
    for p in reads:
        r = p.alignment
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if p.is_refskip or p.is_del:
            other_recs.append((r, None, "del/skip")); continue
        b = p.query_position
        base = r.query_sequence[b] if b is not None else None
        qpos = r.get_aligned_pairs(matches_only=False)
        bq = 0
        if b is not None:
            # find index into qual array: query_position is offset into query with deletions removed
            bq = r.query_qualities[b] if r.query_qualities is not None else 0
        rec = {
            "qname": r.query_name, "flag": r.flag, "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "bq": bq,
            "base": base, "start": r.reference_start, "end": r.reference_end,
            "end_dist_left": b, "end_dist_right": (r.query_length - 1 - b) if b is not None else None,
            "nm": r.get_tag("NM") if r.has_tag("NM") else -1,
            "dup": r.is_duplicate, "proper": r.is_proper_pair,
            "mate_ref": r.next_reference_id, "mate_pos": r.next_reference_start,
            "sa": r.has_tag("SA"), "cigar": r.cigarstring,
            "seq": r.query_sequence,
        }
        if base == ALT:
            alt_recs.append(rec)
        elif base == REF:
            ref_recs.append(rec)
        else:
            other_recs.append((r, rec, base))

    print(f"total primary: {len(alt_recs)+len(ref_recs)+len([o for o in other_recs if o[1]])}")
    print(f"alt={len(alt_recs)} ref={len(ref_recs)}")

    # NM comparison alt vs ref
    for label, recs in (("alt", alt_recs), ("ref", ref_recs)):
        nms = [x["nm"] for x in recs]
        mqs = [x["mapq"] for x in recs]
        print(f"{label}: n={len(recs)} NM mean={statistics.mean(nms):.2f} med={statistics.median(nms)} max={max(nms)} | "
              f"MQ mean={statistics.mean(mqs):.1f} med={statistics.median(mqs)} | end_dist med={statistics.median([min(x['end_dist_left'], x['end_dist_right']) for x in recs])}")

    # mismatch landscape: which other positions on alt reads differ vs ref reads -> paralog/shared-motif signature
    # find read start positions of alt reads and group
    alts_by_start = collections.defaultdict(list)
    for r in alt_recs:
        alts_by_start[r["start"]].append(r)
    print("alt distinct start positions:", len(alts_by_start), sorted(alts_by_start))

    # pair structure: do alt reads come as proper pairs, mates nearby?
    frags = set()
    for r in alt_recs:
        frags.add((r["qname"], r["flag"] & 64, r["flag"] & 128))
    print("alt distinct fragment names:", len(frags))

    # common mismatch pattern among alt reads with decent MQ: look one representative seq vs ref consensus
    # build alt-read mismatch multiset (positions of non-reference bases relative to reference)
    # simple approach: for each alt read, list offset-of-base differences vs the most common ref-read sequence
    # too heavy w/o ref; instead: for alt reads, count how many have second mismatch at same query offset
    def mism_offsets(seq, refseq):
        return [i for i, (a, c) in enumerate(zip(seq, refseq)) if a != c]
    refseqs = Counter(x["seq"] for x in ref_recs)
    ref_cons = refseqs.most_common(1)[0][0] if refseqs else None
    if ref_cons:
        pat = Counter()
        for r in alt_recs:
            offs = tuple(mism_offsets(r["seq"], ref_cons))
            pat[offs] += 1
        print("alt-read mismatch offset patterns (top 8):", pat.most_common(8))
    # ref reads with mismatches too
    if ref_cons:
        pat_r = Counter()
        for r in ref_recs:
            offs = tuple(mism_offsets(r["seq"], ref_cons))
            if offs: pat_r[offs] += 1
        print("ref-read mismatch offset patterns count:", sum(pat_r.values()), "of", len(ref_recs), "(top5):", pat_r.most_common(5))

    # alt read detail table
    print("alt reads (qname strand MQ BQ enddists NM dup proper matepos SA start):")
    for r in sorted(alt_recs, key=lambda x: x["start"]):
        print(f"  {r['qname']} {r['strand']} mq={r['mapq']} bq={r['bq']} ed={min(r['end_dist_left'], r['end_dist_right'])} nm={r['nm']} dup={r['dup']} prop={r['proper']} mate_chr={r['mate_ref']} matepos={r['mate_pos']} start={r['start']}")
    # local context: bases at pos-5..pos+5 across all reads to spot neighboring variant alleles
    # use pileup positions around
    print("context: per-position alt counts within +/-10bp (G/A/C/T -> which bases at each offset)")
    win = 10
    start, end = POS - win, POS + win
    sub = fh.fetch(CHROM, start, end)
    counts = collections.defaultdict(Counter)
    for r in sub:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for rp, q in r.get_aligned_pairs(matches_only=True):
            if start <= rp < end:
                counts[rp][r.query_sequence[q]] += 1
    for rp in sorted(counts):
        refbase = REF if rp == VPOS else "?"
        c = counts[rp]
        tot = sum(c.values())
        non = {k: v for k, v in c.items() if v / tot > 0.02 and k != (c.most_common(1)[0][0] if tot else None)}
        print(f"  pos1={rp+1}: top={c.most_common(2)}")

fh = open_tumor()
analyze(fh, "TUMOR")
analyze(open_normal(), "NORMAL")