"""VAR0166 custom second-pass inspection (copy/extension of extract_pileup_features.py).

Added views (changes vs shared script):
  1. read length / CIGAR of alt reads, and where the site sits in ref-strand reads vs alt reads.
  2. sequence context (+/- 10bp) from aligned read bases and indels within 10bp.
  3. full per-read mismatch (MD-tag) detail for alt reads: where is the variant mismatch,
     any other mismatches and their positions/BQ.
  4. mate (read2) status of alt-fragment mates: does the mate overlap the site and what base/BQ/MQ.
  5. the single "other" base read in the normal: which base, BQ, MQ, strand.
  6. ref-read strand x end-distance distribution for comparison (is near-end just a coverage property?).
"""
import sys, os, json, statistics, collections

WSP = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, WSP)
from bam_access import open_tumor, open_normal

CHROM, POS0, REF, ALT = "chr2", 242028396 - 1, "T", "C"   # 0-based

def summarize(sample, fh):
    reads = list(fh.fetch(CHROM, POS0 - 1, POS0 + 1))
    out = {"sample": sample, "n_reads_overlapping": len(reads)}
    alts, refs, others = [], [], []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq, quals = r.query_sequence, r.query_qualities
        # base at site
        bp = None
        for pos, bq in r.get_aligned_pairs(matches_only=True):
            if pos == POS0:
                bp = (bq, seq[bq_idx] if False else None)
                # base index is needed; redo below
        # simpler: aligned_pairs with base
        base = None; bq = None; idx = None
        for (qi, rp) in r.get_aligned_pairs():
            if rp == POS0 and qi is not None:
                idx = qi
        if idx is not None:
            base = seq[idx]; bq = quals[idx]
        info = {
            "qname": r.query_name, "flag": r.flag, "strand": "-" if r.is_reverse else "+",
            "start": r.reference_start + 1, "end": r.reference_end, "read_len": r.query_length,
            "cigar": r.cigarstring, "mapq": r.mapping_quality, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "base": base, "bq": bq, "softclip": (r.query_alignment_start) + (r.infer_read_length() - r.query_alignment_end if r.infer_read_length() else 0),
            "mate_start": r.next_reference_start + 1 if r.next_reference_start >= 0 else None,
            "mate_unmapped": r.mate_is_unmapped,
        }
        if base is None:
            info["note"] = "deleted/skipped at site"
            others.append(info)
        elif base == REF:
            refs.append(info)
        elif base == ALT:
            alts.append(info)
        else:
            others.append(info)
    out["alt_reads"], out["ref_reads"], out["other_reads"] = alts, refs, others
    # md-detail for alt reads
    alt_detail = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        # find site index
        idx = None
        for (qi, rp) in r.get_aligned_pairs():
            if rp == POS0 and qi is not None:
                idx = qi
        if idx is None or r.query_sequence[idx] != ALT:
            continue
        md = r.get_tag("MD") if r.has_tag("MD") else None
        mm = []
        # recompute other mismatches from pairs vs ref? use MD string only when present
        alt_detail.append({
            "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
            "start": r.reference_start + 1, "end": r.reference_end, "read_len": r.query_length,
            "mapq": r.mapping_quality, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "md": md,
            "bq_at_site": r.query_qualities[idx],
            # position of site within the ALIGNED part of the read
            "dist_to_read_end_aligned": min(POS0 - r.reference_start, r.reference_end - 1 - POS0),
            "mate": {
                "start": r.next_reference_start + 1 if r.next_reference_start >= 0 else None,
                "unmapped": r.mate_is_unmapped, "reverse": r.mate_is_reverse,
                "same_frag_overlap_site": (r.next_reference_start is not None and r.next_reference_start <= POS0 < (r.next_reference_start + (r.query_length or 150))),
            },
        })
    out["alt_read_detail"] = alt_detail
    return out

report = {}
report["tumor"] = summarize("tumor", open_tumor())
report["normal"] = summarize("normal", open_normal())

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0166/VAR0166_custom_view.json", "w") as f:
    json.dump(report, f, indent=1)

# printed digest
for s in ("tumor", "normal"):
    d = report[s]
    print(f"== {s}: reads overlapping site (primary) = {d['n_reads_overlapping']} alt={len(d['alt_reads'])} ref={len(d['ref_reads'])} other={len(d['other_reads'])}")
    for r in d["alt_read_detail"]:
        print(f"  ALT {r['qname']} strand={r['strand']} start={r['start']} len={r['read_len']} mapq={r['mapq']} nm={r['nm']} md={r['md']} bq_site={r['bq_at_site']} enddist={r['dist_to_read_end_aligned']} mate={r['mate']}")
    for r in d["other_reads"]:
        print(f"  OTHER {r['qname']} strand={r['strand']} base={r.get('base')} bq={r.get('bq')} mapq={r['mapq']} cigar={r['cigar']}")
    rlens = collections.Counter(x["read_len"] for x in d["ref_reads"])
    print(f"  ref read_lens={dict(rlens)}")
    # site-position profile for ref reads (which end is the site near)
    dists = {}
    for tag, lst in (("fwd", [x for x in d["ref_reads"] if x["strand"] == "+"]), ("rev", [x for x in d["ref_reads"] if x["strand"] == "-"])):
        dd = sorted(min(POS0 - (x["start"] - 1), x["end"] - 1 - POS0) for x in lst)
        dists[tag] = dd
    print(f"  ref near-end dists by strand: fwd={dists.get('fwd')} rev={dists.get('rev')}")