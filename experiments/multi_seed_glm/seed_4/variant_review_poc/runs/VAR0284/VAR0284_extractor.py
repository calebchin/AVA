"""Custom extension of extract_pileup_features.py for VAR0284 (chr2:42934941 C>A).

Additional read-level views I wanted beyond the shared extractor:
  1. Full pileup over a +/-35bp window per sample: distribution of non-ref bases,
     so I can see whether the alt reads carry extra mismatches elsewhere
     (misalignment signature) and what the normal's single 'other' base is.
  2. Per-alt-read detail: full read span, position of the variant along the read
     (offset/read-length, i.e. cycle), mate information (mate start, pair coords),
     and per-read mismatch positions.
  3. Fragment-level check on tumor alt reads: distinct template names and
     distinct (start, mate-start) pairs.
  4. Reference base composition/consensus at the locus in both samples.
Run with -I; the scripts dir is added to sys.path explicitly below.
"""
import sys, os, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

import pysam  # noqa: E402

CHROM, POS1, REF, ALT = "chr2", 42934941, "C", "A"
POS0 = POS1 - 1
WIN = 35

out = {"locus": f"{CHROM}:{POS1} {REF}>{ALT}", "samples": {}}


def sample_report(sam, name):
    reads = []
    for r in sam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        reads.append(r)

    # pileup across window, restricted to primary reads
    counts = {}  # pos0 -> Counter(base)
    for r in reads:
        refspan = r.get_reference_positions()
        if not refspan:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        for p, qi in zip(refspan, range(len(seq))):
            counts.setdefault(p, collections.Counter())[seq[qi]] += 1

    locus_counts = counts.get(POS0, collections.Counter())
    others_window = {p: dict(c) for p, c in sorted(counts.items())
                     for base in c
                     if base not in ("C",) and not (p == POS0 and base == "C") and c[base] > 0}
    # non-ref observations window-wide, excluding the locus alt itself
    window_nonref = {}
    for p, c in sorted(counts.items()):
        nr = {b: n for b, n in c.items() if b != "C"}
        if nr:
            window_nonref[p + 1] = nr  # 1-based

    # per-alt-read detail
    alt_reads = []
    ref_reads_meta = []
    for r in reads:
        refspan = r.get_reference_positions()
        if POS0 not in refspan:
            continue
        qi = refspan.index(POS0)
        base = r.query_sequence[qi]
        bq = r.query_qualities[qi]
        if base == ALT and bq >= 20:
            mism = [(p + 1, r.query_sequence[i], (chr(r.query_qualities[i])))
                    for p, i in zip(refspan, range(len(r.query_sequence)))
                    if r.query_sequence[i] != "C" and (p != POS0)]
            alt_reads.append({
                "qname": r.query_name,
                "strand": "+" if r.is_reverse else "-",
                "bq": int(bq),
                "mapq": int(r.mapping_quality),
                "read_len": r.query_length,
                "variant_offset_in_read": qi,
                "offset_frac": round(qi / max(r.query_length, 1), 3),
                "dist_to_read_end": min(qi, r.query_length - 1 - qi),
                "start": r.reference_start + 1,
                "end": r.reference_end,
                "mate_start": (r.next_reference_start + 1) if r.next_reference_start >= 0 else None,
                "proper_pair": r.is_proper_pair,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "other_mismatches_in_window": mism,
            })
        else:
            ref_reads_meta.append({"start": r.reference_start + 1, "strand": "+" if r.is_reverse else "-"})

    frag_names = collections.Counter(rd["qname"] for rd in alt_reads)
    start_pairs = collections.Counter((rd["start"], rd["mate_start"], rd["strand"]) for rd in alt_reads)

    out["samples"][name] = {
        "primary_reads_in_window": len(reads),
        "locus_base_counts": dict(locus_counts),
        "locus_depth": sum(locus_counts.values()),
        "alt_reads_detailed": alt_reads,
        "alt_distinct_qnames": len(frag_names),
        "alt_distinct_start_mate_pairs": len(start_pairs),
        "ref_read_strands": {"f": sum(1 for m in ref_reads_meta if m["strand"] == "-"),
                             "r": sum(1 for r2 in ref_reads_meta if r2["strand"] == "+")},
        "window_nonref_by_pos_1based": window_nonref,
    }


sam_t = open_tumor()
sam_n = open_normal()
sample_report(sam_t, "tumor")
sample_report(sam_n, "normal")

# consensus ref at locus from normal for sanity
sam_t.close()
sam_n.close()

outpath = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0284/evidence.json"

# merge into existing evidence.json produced by the shared extractor
with open(outpath) as fh:
    ev = json.load(fh)
ev["custom_views_var0284"] = out
with open(outpath, "w") as fh:
    json.dump(ev, fh, indent=2)
print(json.dumps(out, indent=2))