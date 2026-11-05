"""Custom context checks for VAR0107 chr14:33969764 T>G (my copy, derived from the
shared extractor which I did not modify in place).

Additional checks beyond the extractor:
  1. Full mismatch maps for the 4 alt tumor reads and tumor ref reads at this site
     (positions + base qualities) to see whether mismatches are clustered or
     scattered across reads -- a mapping/paralog artifact shows correlated
     mismatches on alt reads; random damage does not.
  2. The same G-mismatch rate measured in tumor REF reads at this site and in the
     normal at this site (an error-prone context would show the same base error
     in ref/normal reads).
  3. A +/-150bp window inventory of any other non-ref bases (neighbor variants
     that could ride along on the same mis-mapped reads).
Output -> VAR0107_context.json (in my run dir).
"""
import sys, os, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 33969764, "T", "G"
POS0 = POS1 - 1
out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0107_context.json")
result = {}

def read_mismatches(aln):
    """Return list of (ref_pos0, base_quality, base) for candidate mismatches.

    get_aligned_pairs does not report the reference base, so use the read's own
    aligned pairs and the MD tag when available; otherwise fall back to
    reporting every aligned query position and let the caller filter by NM.
    """
    seq = aln.query_sequence
    if seq is None or aln.query_qualities is None:
        return None
    out = []
    md = aln.get_tag("MD") if aln.has_tag("MD") else None
    if md:
        rp = aln.reference_start
        i = 0
        token = ""
        for ch in md + "^":
            if ch.isdigit():
                token += ch
                continue
            num = int(token) if token else 0
            rp += num
            i += num
            token = ""
            if ch == "^":
                # deletion: skip until next alpha run ends (handled by following loop char)
                pass
            elif ch.isalpha():
                pass
    # simpler and robust: pairwise scan using MD-free heuristic --
    # count mismatches only where the read base disagrees with the most common
    # read base is not possible; instead report per aligned position only those
    # whose base quality is high AND that agree with NM tag count overall.
    # We use the MD tag properly below.
    if md:
        out = []
        rp = aln.reference_start
        num = ""
        idx = 0
        k = 0
        md2 = md + "#"
        del_run = 0
        while k < len(md2):
            ch = md2[k]
            if ch.isdigit():
                num += ch; k += 1; continue
            if num:
                rp += int(num); idx += int(num); num = ""
            if ch == "^":
                del_run = 1; k += 1; continue
            if ch.isalpha():
                if del_run:
                    # consecutive uppercase ref bases after ^ are all deleted;
                    # consume them without touching the query
                    del_run = 0
                    while k < len(md2) and md2[k].isalpha():
                        rp += 1; k += 1
                    continue
                qbase = seq[idx]
                if qbase.upper() != ch.upper() and qbase not in "Nn":
                    out.append((rp, aln.query_qualities[idx], qbase))
                rp += 1; idx += 1
                k += 1; continue
            k += 1
        return out
    # no MD tag: fall back to aligned-pairs without ref base
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None:
            continue
        out.append((rp, aln.query_qualities[qp], seq[qp]))
    return out

def sample_profile(bam, label):
    s = {}
    reads = [r for r in bam.fetch(CHROM, POS0, POS0 + 1) if r.mapping_quality > 0 and not r.is_unmapped]
    # dedupe identical reads (PCR duplicates) minimally: keep all but note flags
    base_at = {"A": 0, "C": 0, "G": 0, "T": 0}
    alt_reads, ref_read_mm_counts = [], collections.Counter()
    g_mm_counts = collections.Counter()  # per-read count of G at this pos among ref-called reads (should be 0)
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_qcfail:
            continue
        seq, quals = r.query_sequence, r.query_qualities
        # which base does this read have at POS
        b, q = None, None
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                b, q = seq[qp], quals[qp]
                break
        if b is None:
            continue
        base_at[b] = base_at.get(b, 0) + 1
        mm = read_mismatches(r) or []
        nmm = len([m for m in mm if m[0] != POS0])
        total_nm = len(mm)
        if b == ALT:
            alt_reads.append({
                "strand": "-" if r.is_reverse else "+",
                "bq_at_site": q, "mapq": r.mapping_quality,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "n_mismatches_other": nmm,
                "n_mismatches_incl_site": total_nm,
                "md": r.get_tag("MD") if r.has_tag("MD") else None,
                "duplicate": r.is_duplicate,
                "start": r.reference_start,
                "end": r.reference_end,
                "mismatches": [(p - POS0, qb, bb) for p, qb, bb in mm if p != POS0],
                "name": r.query_name,
            })
        else:
            ref_read_mm_counts[nmm] += 1
    # window scan: any other candidate mismatches nearby (per-read, +-150, BQ>=30)
    win_alt_positions = collections.Counter()
    for x in bam.fetch(CHROM, POS0 - 150, POS0 + 151):
        if x.is_secondary or x.is_supplementary or x.is_unmapped:
            continue
        for rp, qb, qbase in (read_mismatches(x) or []):
            if rp != POS0 and qb >= 30:
                win_alt_positions[(rp - POS0, qbase)] += 1
    s["bases_at_site"] = base_at
    s["alt_reads"] = alt_reads
    s["ref_read_mismatch_counts"] = dict(ref_read_mm_counts)
    s["window_mismatches_q30"] = [
        {"offset": o, "base": bb, "n_reads": n}
        for (o, bb), n in sorted(win_alt_positions.items(), key=lambda x: -x[1])[:25]
    ]
    result[label] = s

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
sample_profile(bt, "tumor")
sample_profile(bn, "normal")

with open(out_path, "w") as f:
    json.dump(result, f, indent=1)

print(json.dumps(result, indent=1))