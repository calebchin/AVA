"""Derived features for VAR0239 (my own copy; shared scripts untouched).

Adds, at chr6:168587809 G>A:
  - pair-overlap detection (is the same fragment counted twice among alt reads?)
  - mismatch context: per-base non-ref counts in a +/-10 bp window among primary
    non-duplicate reads (a run of low-VAF neighbor mismatches = context artifact)
  - alt-read local sequence quality: mean BQ of the 5 bp flanking the alt base
  - alt read qnames/starts/qualities for eyeballing
"""
import sys, os, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

import pysam  # noqa: E402

CHROM, POS, REF, ALT = "chr6", 168587809, "G", "A"
WIN = 10  # +/- window for context


def fetch_sample(bam, name):
    it = bam.fetch(CHROM, POS - 1, POS)
    rows = []
    for r in it:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        ref_pos = r.get_reference_positions()
        # zero-based index of the variant position within this read
        idx = None
        for i, p in enumerate(ref_pos):
            if p == POS - 1:
                idx = i
                break
        if idx is None:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        base = seq[idx]
        row = {
            "qname": r.query_name,
            "start": r.reference_start,
            "cigar": r.cigarstring,
            "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality,
            "base": base,
            "bq": qual[idx],
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "dup": r.is_duplicate,
            "mate_pos": r.next_reference_start,
            "mate_start_in_locus": False,
            "read_len": len(seq),
        }
        # does the MATE also cover this locus? (fetch mate region roughly)
        if r.is_paired and r.next_reference_start >= 0:
            # approximate: mate covers locus if |fragment| spans it.
            frag_len = abs(r.template_length) if r.template_length else None
            if frag_len:
                fStart = min(r.reference_start, r.next_reference_start)
                fEnd = max(r.reference_start, r.next_reference_start) + r.reference_length if False else None
                row["template_len"] = r.template_length
        rows.append(row)
    # count bases per fragment (qname) to catch double counting
    qname_bases = collections.defaultdict(collections.Counter)
    for row in rows:
        qname_bases[row["qname"]][row["base"]] += 1
    dup_frag_with_alt = sum(1 for q, c in qname_bases.items() if c[ALT] >= 1 and (c[REF] >= 1 or sum(c.values()) > 1))
    return rows, qname_bases, dup_frag_with_alt


def context_mismatch_profile(rows, skip_flag):
    """Per-offset non-ref counts in +/-WIN window across deduplicate primary reads."""
    counts = collections.defaultdict(collections.Counter)
    for r in rows:
        pos0 = POS - 1
        start = r.get_reference_positions(full_length=True)
        for off in range(-WIN, WIN + 1):
            p = pos0 + off
            if 0 <= p < len(start) and start[p] is not None:
                i = start[p]
                pass
        # simpler: use pairwise base/quality arrays
    return counts


def window_mismatches(bam, name):
    """Count non-ref bases at each offset in [POS-WIN, POS+WIN] on primary nondup reads."""
    bam_lo = POS - 1 - WIN
    bam_hi = POS + WIN
    profiles = collections.defaultdict(collections.Counter)
    per_read_mismatch = collections.Counter()
    for r in bam.fetch(CHROM, bam_lo, bam_hi):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        rp = r.get_reference_positions()
        qs = r.query_sequence
        qual = r.query_qualities
        for p in rp:
            if p is None:
                continue
            if bam_lo <= p <= bam_hi:
                off = p - (POS - 1)
                b = qs[rp.index(p)]
                q = qual[rp.index(p)]
                profiles[off][b] += 1
                if b != REF and off != 0:
                    per_read_mismatch[r.query_name] += 1
    return profiles, per_read_mismatch


def main():
    out = {"variant_id": "VAR0239", "derived": {}}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        bam = opener()
        rows, qname_bases, dup_frag = fetch_sample(bam, name)
        alt_rows = [r for r in rows if r["base"] == ALT]
        ref_rows = [r for r in rows if r["base"] == REF]
        prof, prm = window_mismatches(bam, name)
        # alt-read flanking quality
        flank_q = []
        for r in alt_rows:
            pass
        # re-walk for alt reads to get flanking quals
        flanks = []
        for r in bam.fetch(CHROM, POS - 1, POS):
            if r.is_secondary or r.is_supplementary or r.is_duplicate:
                continue
            rp = r.get_reference_positions()
            if POS - 1 not in rp:
                continue
            idx = rp.index(POS - 1)
            if r.query_sequence[idx] != ALT:
                continue
            qs = r.query_qualities
            lo = max(0, idx - 5)
            fl = [int(x) for x in qs[lo: idx]]
            fr = [int(x) for x in qs[idx + 1: idx + 6]]
            flanks.append({"qname": r.query_name, "left_q": fl, "right_q": fr,
                           "avg_flank": (sum(fl) + sum(fr)) / (len(fl) + len(fr)) if (fl or fr) else None})
        out["derived"][name] = {
            "dup_fragment_with_alt": dup_frag,
            "fragments_per_alt_qname": {q: dict(c) for q, c in qname_bases.items() if c[ALT] >= 1},
            "window_mismatch_profile": {str(k): dict(v) for k, v in sorted(prof.items(), key=lambda x: int(x[0]))},
            "reads_with_extra_mismatch_in_window": sum(1 for v in prm.values() if v > 0),
            "alt_read_flank_qual": flanks,
            "alt_read_meta": [{k: r[k] for k in ("qname", "start", "strand", "mapq", "bq", "nm", "dup")} for r in alt_rows],
        }
        bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0239/derived_features.json", "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out["derived"]["tumor"], indent=2)[:4000])
    print("---- normal ----")
    print(json.dumps(out["derived"]["normal"], indent=2)[:1500])


if __name__ == "__main__":
    main()