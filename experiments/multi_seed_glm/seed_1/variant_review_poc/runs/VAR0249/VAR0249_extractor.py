#!/usr/bin/env python
"""Modified extractor copy for VAR0249 (chr9:131328480 A>G).

Additions beyond the shared extractor:
  B1. Mismatch spectrum by distance-from-read-end around the locus (tumor) --
      is end-proximal mismatching generally elevated, and is A>G specifically
      the dominant end error?
  B2. Consensus sequence context +-20bp -- homopolymer / repeat check.
  B3. Per-alt-read: query cycle offset, read length, and what base the same
      fragment's MATE carries at the locus (independent molecule confirmation).
  B4. Neighbor non-ref-allele scan +-30bp (low-VAF noise / cluster check).

All data comes from ONE fetch per sample (reads cached in a list) because the
remote BAM streaming is flaky across many separate range requests.
"""
import sys, json, collections, itertools, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS = "chr9", 131328480
REF, ALT = "A", "G"
POS0 = POS - 1
W = 260  # window half-width for fragment mate search


def fetch_once(bam, chrom, start, end, tries=5):
    last = None
    for i in range(tries):
        try:
            return [r for r in bam.fetch(chrom, start, end)
                    if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]
        except (OSError, IOError, ValueError) as e:
            last = e
            time.sleep(2 + 2 * i)
    raise last


def base_qual_at(read, pos0):
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == pos0:
            return read.query_sequence[qp], read.query_qualities[qp], qp
    return None, None, None


out = {"variant_id": "VAR0249", "locus": f"{CHROM}:{POS}", "ref": REF, "alt": ALT}
samples = {"tumor": open_tumor(), "normal": open_normal()}

for sname, bam in samples.items():
    reads = fetch_once(bam, CHROM, POS0 - W, POS0 + W)
    # reads overlapping the locus position itself
    at_locus = [r for r in reads if r.reference_start <= POS0 < r.reference_end]
    out[f"{sname}_n_primary_at_locus"] = len(at_locus)

    # ---- consensus +-40 for context/spectrum and base at locus ----
    POS_LO, POS_HI = POS0 - 40, POS0 + 40
    bases_by_pos = collections.defaultdict(collections.Counter)
    for r in at_locus:
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if POS_LO <= rp <= POS_HI:
                bases_by_pos[rp][r.query_sequence[qp]] += 1
    consensus = {rp: c.most_common(1)[0][0] for rp, c in bases_by_pos.items()}
    out[f"{sname}_consensus_at_locus"] = consensus.get(POS0, REF)

    # ---- alt read detail + mate-of-fragment check ----
    alt_detail = []
    by_qname = collections.defaultdict(list)
    for r in reads:
        by_qname[r.query_name].append(r)
    for r in at_locus:
        b, q, qp = base_qual_at(r, POS0)
        if b is None or b != ALT:
            continue
        dl = POS0 - r.reference_start
        dr = r.reference_end - 1 - POS0
        d = {"qname": r.query_name, "strand": "-" if r.is_reverse else "+", "bq": q,
             "mapq": r.mapping_quality, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
             "start": r.reference_start, "end": r.reference_end,
             "read_len": r.infer_read_length(), "qoff": qp,
             "cycle_frac": round(qp / max(1, r.infer_read_length()), 3),
             "d_left": dl, "d_right": dr, "d_end": min(dl, dr),
             "proper": r.is_proper_pair, "cigar": r.cigarstring,
             "softclip_l": r.query_alignment_start, "softclip_r": r.infer_read_length() - r.query_alignment_end}
        # mate = another primary alignment of the same fragment
        d["mate_covers_locus"] = False
        d["mate_base"] = None
        for m in by_qname.get(r.query_name, []):
            if m is r or m.is_secondary or m.is_supplementary:
                continue
            mb, mq, _ = base_qual_at(m, POS0)
            if mb is not None:
                d["mate_covers_locus"] = True
                d["mate_base"] = mb
                d["mate_bq"] = mq
                d["mate_mapq"] = m.mapping_quality
                d["mate_d_end"] = min(POS0 - m.reference_start, m.reference_end - 1 - POS0)
        alt_detail.append(d)
    out[f"{sname}_alt_read_detail"] = alt_detail

    if sname != "tumor":
        continue

    # ---- B1: base-by-end-distance at the locus (background G rate among A reads) ----
    bucket_reads = collections.defaultdict(collections.Counter)
    bucket_mism = collections.defaultdict(collections.Counter)
    for r in at_locus:
        b, q, _ = base_qual_at(r, POS0)
        if b is None or b not in "ACGT":
            continue
        dl = POS0 - r.reference_start
        dr = r.reference_end - 1 - POS0
        bucket = "0" if min(dl, dr) == 0 else ("1-4" if min(dl, dr) <= 4 else ("5-9" if min(dl, dr) <= 9 else "10+"))
        bucket_reads[bucket][b] += 1
        if b != consensus.get(POS0, REF):
            bucket_mism[bucket][b] += 1
    out["tumor_locus_bases_by_min_end_dist"] = {
        bk: {"n": sum(c.values()), "bases": dict(c), "nonconsensus": dict(bucket_mism[bk])}
        for bk, c in sorted(bucket_reads.items())}

    # ---- B1b: mismatch spectrum (REF>ALT) by min-end-dist, locus +-40 ----
    mm = collections.defaultdict(collections.Counter)
    for r in at_locus:
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if not (POS_LO <= rp <= POS_HI):
                continue
            obs = r.query_sequence[qp]
            cons = consensus[rp]
            if obs == cons or obs not in "ACGT" or cons not in "ACGT":
                continue
            dl = rp - r.reference_start
            dr = r.reference_end - 1 - rp
            mind = min(dl, dr)
            bucket = "0" if mind == 0 else ("1-4" if mind <= 4 else ("5-9" if mind <= 9 else "10+"))
            mm[bucket][f"{cons}>{obs}"] += 1
    out["tumor_mismatch_spectrum_by_min_end_dist"] = {
        bk: {"total": sum(c.values()), "A_to_G": c.get("A>G", 0), "G_to_A": c.get("G>A", 0),
             "C_to_T": c.get("C>T", 0), "T_to_C": c.get("T>C", 0), "top": c.most_common(8)}
        for bk, c in sorted(mm.items())}

    # ---- B2: local context / homopolymer ----
    ctx = "".join(consensus.get(rp, "?") for rp in range(POS0 - 20, POS0 + 21))
    runs = [len(list(g)) for _, g in itertools.groupby(ctx)]
    out["local_context_41bp"] = ctx
    out["max_homopolymer_run"] = max(runs) if runs else 0

    # ---- B4: neighbor non-ref scan +-30 ----
    nb = {}
    for rp in range(POS0 - 30, POS0 + 31):
        if rp == POS0 or rp not in bases_by_pos:
            continue
        c = bases_by_pos[rp]
        tot = sum(c.values())
        cons = consensus[rp]
        noncons = {b: v for b, v in c.items() if b != cons}
        if noncons:
            bb, vv = max(noncons.items(), key=lambda x: x[1])
            nb[rp + 1] = {"cons": cons, "n": tot, "top_noncons": bb, "count": vv,
                          "vaf_noncons": round(vv / tot, 3)}
    out["neighbor_nonref_scan"] = nb
    out["neighbor_nonref_sites_gt10pct"] = {k: v for k, v in nb.items() if v["vaf_noncons"] > 0.10}

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0249/evidence_extra.json", "w") as f:
    json.dump(out, f, indent=2, default=str)

print(json.dumps({k: v for k, v in out.items()
                  if k not in ("tumor_alt_read_detail", "normal_alt_read_detail",
                               "neighbor_nonref_scan")}, indent=2, default=str))
print("--- alt read detail (tumor) ---")
print(json.dumps(out["tumor_alt_read_detail"], indent=2, default=str))
print("--- alt read detail (normal) ---")
print(json.dumps(out["normal_alt_read_detail"], indent=2, default=str))
print("--- neighbor scan >10% ---")
print(json.dumps(out["neighbor_nonref_sites_gt10pct"], indent=2, default=str))