#!/usr/bin/env python
"""Modified copy of the shared extractor, for VAR0283 (chr19:42482665 C>T).
Changes vs the shared script (extra features only, base report reproduced):
 1) Local-context profile: per base in a +/-30bp window, tumor/normal consensus
    bases, to see whether the site sits in a cloud of other low-freq mismatches.
 2) Per-alt-read full mismatch detail: every position in the read whose base
    differs from the LOCAL CONSENSUS (computed from the +/-30bp pileup),
    including C->T mismatches elsewhere in the read (error-pattern check).
 3) Read geometry for alt reads: full read length, exact left/right end
    distances, CIGAR (indels near site?), insert size, mate pos, dup/flags.
 4) Fraction of alt-read mismatches that are C->T vs other changes (context
    error / FFPE-style C>T deamination hint).
 5) Normal pileup: any non-ref bases at all in the window (noise floor).
"""
import json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 42482665, "C", "T"
POS0 = POS1 - 1
WIN = 30


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def fetch_window_reads(bam, chrom, pos0, win):
    """All reads overlapping pos0 +/- win, as raw dicts with ref coord span."""
    out = []
    for aln in bam.fetch(chrom, max(pos0 - win, 0), pos0 + win + 1):
        out.append(aln)
    return out


def window_consensus(reads, pos0, win):
    """Return {refpos: (consensus_base, depth, freq_of_consensus)} for unblocked positions."""
    tally = {}
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            if pos0 - win <= rp <= pos0 + win:
                tally.setdefault(rp, {}).setdefault(aln.query_sequence[qp].upper(), []).append(
                    int(aln.query_qualities[qp]) if aln.query_qualities else 0)
    cons = {}
    for rp, d in tally.items():
        tot = sum(len(v) for v in d.values())
        best_b, best_n = None, -1
        for b, v in d.items():
            if len(v) > best_n:
                best_b, best_n = b, len(v)
        cons[rp] = dict(consensus=best_b, depth=tot, freq=round(best_n / tot, 4),
                        bq_med=float(st.median(d[best_b])) if d[best_b] else None)
    return cons


def read_mismatches(aln, cons, pos0, win):
    """Per-read mismatches vs local consensus in window. Returns detail."""
    mm = []
    if aln.query_sequence is None:
        return mm
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or qp is None:
            continue
        if pos0 - win <= rp <= pos0 + win and rp in cons:
            b = aln.query_sequence[qp].upper()
            if b != cons[rp]["consensus"]:
                bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                mm.append(dict(rp=rp, read_base=b, consensus=cons[rp]["consensus"],
                               bq=bq, dist_from_site=rp - POS0,
                               is_ct=(cons[rp]["consensus"] == "C" and b == "T")))
    return mm


def geometry(aln):
    cigars = aln.cigartuples or []
    return dict(read_len=aln.query_length, cigar=[(op, l) for op, l in cigars],
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                insert_size=aln.template_length, mate_ref_start=None if aln.mate_is_unmapped else aln.next_reference_start,
                dup=aln.is_duplicate, qc=aln.is_qcfail, proper=aln.is_proper_pair,
                nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None))


report = dict(variant_id="VAR0283", locus=f"{CHROM}:{POS1}", change=f"{REF}>{ALT}",
              win_bp=WIN, changes="see module docstring")

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = fetch_window_reads(bam, CHROM, POS0, WIN)
    cons = window_consensus(reads, POS0, WIN)
    site_cons = cons.get(POS0)
    # alt supporting reads (unfiltered view, primary only)
    alt_reads = []
    nonref_cols = {}
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                b = aln.query_sequence[qp].upper()
                if b == ALT and not aln.is_duplicate:
                    md = read_mismatches(aln, cons, POS0, WIN)
                    other_mm = [m for m in md if m["dist_from_site"] != 0]
                    ct_mm = [m for m in other_mm if m["is_ct"]]
                    n_mm = len(other_mm)
                    ct_frac = (len(ct_mm) / n_mm) if n_mm else None
                    alt_reads.append(dict(strand="-" if aln.is_reverse else "+",
                                          mapq=int(aln.mapping_quality),
                                          nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                                          softclip=softclip_len(aln), geometry=geometry(aln),
                                          mismatches_vs_consensus=md,
                                          non_site_mismatch_count=n_mm,
                                          non_site_ct_frac=ct_frac))
                cnt = nonref_cols.setdefault(POS0, {}).setdefault(b, 0)
                nonref_cols[POS0][b] += 1
        # whole-window alt-cloud check: any other position with >1 low-freq non-consensus
    cloud = {}
    for rp, c in cons.items():
        # recompute non-consensus counts quickly
        nb = {}
        for aln in reads:
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if aln.query_sequence is None:
                continue
            for qp, r2 in aln.get_aligned_pairs(matches_only=True):
                if r2 == rp:
                    b = aln.query_sequence[qp].upper()
                    if b != c["consensus"]:
                        nb[b] = nb.get(b, 0) + 1
        if nb and abs(rp - POS0) <= WIN:
            cloud[abs(rp - POS0) if rp != POS0 else "SITE"] = (
                dict(offset=(rp - POS0), depth=c["depth"], noncons=nb, consensus=c["consensus"]))
    # primary unfiltered site counts (dup included, like raw IGV)
    site_raw = nonref_cols.get(POS0, {})
    report[tag] = dict(site_consensus=site_cons, site_raw_bases=site_raw,
                       alt_reads_detail=alt_reads,
                       window_nonconsensus=cloud)
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0283/extra_context.json", "w") as fh:
    json.dump(report, fh, indent=2)

print("TUMOR site_raw_bases:", report["tumor"]["site_raw_bases"])
print("NORMAL site_raw_bases:", report["normal"]["site_raw_bases"])
for a in report["tumor"]["alt_reads_detail"]:
    g = a["geometry"]
    print("ALT read:", {k: a[k] for k in ("strand", "mapq", "nm", "non_site_mismatch_count", "non_site_ct_frac")})
    print("   geom:", {k: g[k] for k in ("read_len", "ref_start", "ref_end", "insert_size", "mate_ref_start", "dup")})
    print("   cigar:", g["cigar"])
    print("   mismatches:", a["mismatches_vs_consensus"])
print("NORMAL alt-detail:", report["normal"]["alt_reads_detail"])
print("window non-consensus cloud (tumor):")
for k in sorted(report["tumor"]["window_nonconsensus"], key=str):
    print("  ", k, report["tumor"]["window_nonconsensus"][k])
print("window non-consensus cloud (normal):")
for k in sorted(report["normal"]["window_nonconsensus"], key=str):
    print("  ", k, report["normal"]["window_nonconsensus"][k])