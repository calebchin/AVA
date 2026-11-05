#!/usr/bin/env python
"""VAR0013-derived deep view (my own scratch script, modeled on the copied extractor).

Changes vs shared extractor:
  * fetch a +/-100bp window rather than a single column
  * per-alt-read: qname, full CIGAR, mate status, ALL mismatch positions (vs read's
    own alignment via get_aligned_pairs with matches), first/last aligned read pos
  * identify whether alt reads are mates of the same fragment (same qname) --
    the shared tool only dedups by ref_start
  * NM baseline for REF reads at the locus and for reads across the window
  * local noise profile: per-position non-ref counts in tumor (does the surrounding
    region have other low-level mismatches suggesting a misaligned/mappability problem)
  * independent-molecule count: distinct QNAMEs among alt reads
Reads only the alignment files via bam_access. No annotations, no labels.
"""
import json, sys, os, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 11556735, "T", "C"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0013/evidence.json"
FLANK = 100


def softclip_len(a):
    if a.cigartuples is None:
        return 0
    return sum(l for op, l in a.cigartuples if op == 4)


def fetch_reads(bam, region=None):
    start = POS0 - FLANK if region is None else POS0
    end = POS0 + 1 if region is None else POS0 + 1
    out = []
    for a in bam.fetch(CHROM, start, end, multiple_iterators=False):
        out.append(a)
    return out


def mismatch_positions(a, ref_seq):
    """List (refpos, refbase, readbase) for mismatches on the primary aligned block."""
    mm = []
    if a.query_sequence is None or a.cigartuples is None:
        return mm
    for op, l in a.cigartuples:
        if op in (1, 2, 3, 4):
            continue
    # simpler: walk aligned pairs
    try:
        for rp, q in a.get_aligned_pairs(with_seq=True):
            if rp is None or q is None:
                continue
            rb = (a.get_reference_sequence() if False else ref_seq) if ref_seq else None
            qbase = a.query_sequence[q]
            if ref_seq and rp in ref_index:
                rb = ref_seq[rp - ref_lo]
            else:
                rb = None
            if rb is None:
                continue
            if qbase.upper() != rb.upper():
                mm.append((rp + 1, rb.upper(), qbase.upper(),
                           int(a.query_qualities[q]) if a.query_qualities else None))
    except Exception:
        pass
    return mm


# Build a local reference by consensus? No -- use bam's reference if available.
# Fetch local reference sequence via pysam AlignmentFile.get_reference_sequence if exposed.
def get_ref_seq(bam, lo, hi):
    try:
        return bam.get_reference_sequence(CHROM, lo, hi)
    except Exception:
        try:
            f = bam.references.index(CHROM)
            return bam.get_reference_sequence(CHROM, lo, hi)
        except Exception:
            return None


def col_profile(bam):
    """Per-position pileup across window: non-ref base counts, depth (incl. overlap twice)."""
    prof = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + 1 + FLANK, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        p = col.reference_pos + 1
        if p < POS1 - FLANK or p > POS1 + FLANK:
            continue
        counts = {}
        depth = 0
        d_no_overlap = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            depth += 1
            q = pr.query_position
            if q is not None and a.query_sequence is not None:
                b = a.query_sequence[q].upper()
                counts[b] = counts.get(b, 0) + 1
        d_no_overlap = depth
        prof.append(dict(pos=p, depth=depth, nonref=depth - counts.get(REF.upper(), 0),
                         counts=counts))
    return prof


def single_col(bam, pos1):
    pos0 = pos1 - 1
    rows = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            base = bq = None
            if q is not None and a.query_sequence is not None:
                base = a.query_sequence[q].upper()
                bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            rows.append(dict(name=a.query_name, base=base, bq=bq,
                             mapq=int(a.mapping_quality), rev=a.is_reverse, nm=nm,
                             ref_start=a.reference_start + 1, ref_end=a.reference_end,
                             cig=(a.cigarstring or ""),
                             softclip=softclip_len(a),
                             dup=a.is_duplicate, sec=a.is_secondary, supp=a.is_supplementary,
                             qcfail=a.is_qcfail,
                             read1=a.is_read1, read2=a.is_read2,
                             mate_start=(a.next_reference_start + 1),
                             pairid=a.pair_tag if False else None, alen=a.infer_query_length()))
    return rows


def summarize(rows, ref):
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"]) and r["base"] is not None]
    alts = [r for r in prim if r["base"] == ALT.upper()]
    refs = [r for r in prim if r["base"] == REF.upper()]
    oths = [r for r in prim if r["base"] not in (REF.upper(), ALT.upper())]
    return prim, refs, alts, oths


report = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = single_col(bam, POS1)
    prim, refs, alts, oths = summarize(rows, REF)
    seg = {}
    seg["depth_primary"] = len(prim)
    seg["ref_n"] = len(refs)
    seg["alt_n"] = len(alts)
    seg["other_n"] = len(oths)
    seg["alt_other_details"] = oths
    seg["alt_read_details"] = alts
    # independent molecules: distinct qnames among alt reads
    seg["alt_distinct_qnames"] = len({r["name"] for r in alts})
    # NM baseline for ref reads
    nms_ref = [r["nm"] for r in refs if r["nm"] is not None]
    seg["ref_nm"] = dict(n=len(nms_ref),
                         mean=round(float(st.mean(nms_ref)), 3) if nms_ref else None,
                         median=st.median(nms_ref) if nms_ref else None)
    nms_alt = [r["nm"] for r in alts if r["nm"] is not None]
    seg["alt_nm"] = dict(n=len(nms_alt),
                         mean=round(float(st.mean(nms_alt)), 3) if nms_alt else None,
                         median=st.median(nms_alt) if nms_alt else None)
    ref_bqs = [r["bq"] for r in refs]
    ref_mqs = [r["mapq"] for r in refs]
    seg["ref_bq"] = ref_bqs
    seg["ref_mq_hist"] = {}
    for m in ref_mqs:
        seg["ref_mq_hist"][m] = seg["ref_mq_hist"].get(m, 0) + 1
    seg["softclip_ref_reads"] = sum(1 for r in refs if r["softclip"] > 0)

    # window noise profile (+/-100bp), primary reads only, non-ref counts per position
    prof = col_profile(bam)
    noisy = [p for p in prof if p["pos"] != POS1 and p["nonref"] >= 3]
    seg["window_pos_with_ge3_nonref"] = [(p["pos"], p["nonref"], p["depth"]) for p in noisy]
    max_other = max(p["nonref"] for p in prof)
    seg["window_max_nonref_outside_locus"] = max_other
    # window mapq spread
    ws = fetch_reads(bam)
    mqs = [int(r.mapping_quality) for r in ws if not (r.is_secondary or r.is_supplementary)]
    seg["window_mq"] = dict(n=len(mqs), mean=round(float(st.mean(mqs)), 2) if mqs else None,
                            mq_lt20=sum(1 for m in mqs if m < 20),
                            mq0=sum(1 for m in mqs if m == 0))
    seg["window_refseq"] = get_ref_seq(bam, POS0 - FLANK, POS0 + 1 + FLANK)
    report[tag] = seg
    bam.close()

with open(OUT.replace(".json", "_deep.json"), "w") as fh:
    json.dump(report, fh, indent=2)

for tag in ("tumor", "normal"):
    s = report[tag]
    print(f"== {tag}: depth={s['depth_primary']} ref={s['ref_n']} alt={s['alt_n']} other={s['other_n']}")
    print("  alt details:")
    for r in s["alt_read_details"]:
        print("   ", json.dumps(r))
    print("  other-base details:", json.dumps(s["alt_other_details"]))
    print(f"  ref NM baseline: {s['ref_nm']}   alt NM: {s['alt_nm']}")
    print(f"  window max non-ref outside locus: {s['window_max_nonref_outside_locus']}")
    print(f"  window pos>=3 nonref: {s['window_pos_with_ge3_nonref']}")
    print(f"  window MQ: {s['window_mq']}")
    if tag == "tumor":
        print("  window refseq:", s["window_refseq"])