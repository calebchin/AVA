#!/usr/bin/env python
"""VAR0259 custom read-level exploration supplement (no verdict)."""
import os, sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr2", 54913691 - 1, "G", "T"

out = {}

def collect(bam, chrom=CHROM):
    pos0 = POS0
    recs = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None
            nm = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                pass
            recs.append(dict(qname=aln.query_name, base=base, bq=bq,
                             mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                             nm=nm, start=int(aln.reference_start),
                             mate_start=(None if aln.next_reference_start < 0 else int(aln.next_reference_start)),
                             next_ref_name=aln.next_reference_name,
                             rnext=None if aln.next_reference_id < 0 else aln.next_reference_id,
                             tlen=int(aln.template_length), cigar=aln.cigarstring,
                             dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                             qpos=qpos, qlen=aln.query_length))
    return recs

def primary(base):
    return [r for r in tumor_primary if r["base"] == base]

tumor = collect(bam_access.open_tumor())
normal = collect(bam_access.open_normal())

def primary(recs):
    return [r for r in recs if not (r["dup"] or r["sec"] or r["supp"]) and r["base"] is not None]

tumor_primary = primary(tumor)
alt = [r for r in tumor_primary if r["base"] == ALT]
ref = [r for r in tumor_primary if r["base"] == REF]

# 1. NM baseline for tumor REF reads
nm_ref = [r["nm"] for r in ref if r["nm"] is not None]
out["tumor_ref_nm"] = dict(n=len(nm_ref), mean=round(st.mean(nm_ref), 2) if nm_ref else None,
                           median=st.median(nm_ref) if nm_ref else None,
                           max=max(nm_ref) if nm_ref else None)

# 2. alt read details incl. mate/fragment info
out["tumor_alt_detail"] = [{k: r[k] for k in
    ("qname", "base", "bq", "mapq", "rev", "nm", "start", "mate_start", "rnext", "tlen", "cigar", "dup", "qpos", "qlen")} for r in alt]

# 3. fragment-pair check: any two alt reads with same mate (same template sequenced twice)?
from collections import Counter
pairs = Counter(r["start"] // 1000 for r in alt)
out["alt_start_bins_1kb"] = dict(pairs)

# any alt reads whose mate also covers the locus?
out["alt_mate_overlap_locus"] = [
    dict(qname=r["qname"], start=r["start"], mate_start=r["mate_start"]) for r in alt
    if r["mate_start"] is not None and r["mate_start"] <= POS0 < r["mate_start"] + 150]

# 4. per-fragment: alt position in ref vs mate of the same fragment (do mates of alt fragments show REF?)
alt_starts = set(r["start"] for r in alt)
out["reads_sharing_start_with_alt_read"] = [
    dict(qname=r["qname"], base=r["base"], rev=r["rev"], start=r["start"], mate_start=r["mate_start"], dup=r["dup"])
    for r in tumor_primary if r["start"] in alt_starts]

# 5. mismatch positions in each alt read: is the ALT isolated or in a mismatch cluster?
tbam = bam_access.open_tumor()
mis = []
for r in alt:
    # refetch read by name
    pass

# refetch full alt reads
for aln in tbam.fetch(CHROM, POS0, POS0 + 1):
    if aln.query_sequence is None:
        continue
    qpos = None
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qpos = qp
            break
    if qpos is None or aln.query_sequence[qpos].upper() != ALT:
        continue
    seq = aln.query_sequence
    qual = aln.query_qualities
    # count mismatches positions vs window
    mm = []
    for qp, rp in aln.get_aligned_pairs(matches_only=True):
        if rp is None or rp < 0:
            continue
        # only local window +/-30bp
        if abs(rp - POS0) > 30:
            continue
        refbase_ref = None
        mm.append(None)
    # simpler: list all aligned-pair query/ref disagreeing bases are not derivable without ref seq; instead
    # record qual profile near site and nearby low-BQ bases
    lowbq = [(rp, qp, seq[qp], int(qual[qp])) for qp, rp in aln.get_aligned_pairs(matches_only=True)
             if rp is not None and qual is not None and abs(rp - POS0) <= 30 and int(qual[qp]) < 25]
    out.setdefault("alt_lowbq_near_site", []).append(dict(qname=aln.query_name, start=int(aln.reference_start),
                                                          rev=aln.is_reverse, lowbq=lowbq))
    out.setdefault("alt_qual_profile", []).append(dict(qname=aln.query_name, qpos=qpos,
        bq_window=[int(qual[qpos + d]) if 0 <= qpos + d < len(qual) else None for d in range(-3, 4)]))

# 6. context: ref-read bases at flanking positions to build local haplotype from ref reads? Not possible without reference; skip.
# but do: among ALL tumor primary reads, count alt-like mismatches within +/-5bp window vs majority base (noise floor)
win = 5
noise = {}
for d in range(-win, win + 1):
    colpos = POS0 + d
    if colpos < 0:
        continue
    cnt = Counter()
    for aln in tbam.fetch(CHROM, colpos, colpos + 1):
        if aln.query_sequence is None or aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp == colpos:
                cnt[aln.query_sequence[qp].upper()] += 1
                break
    tot = sum(cnt.values())
    if tot:
        noise[str(d)] = {b: (c, round(c / tot, 4)) for b, c in cnt.items()}
out["neighbor_base_counts_pm5"] = noise

print(json.dumps(out, indent=2, default=str))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0259/custom_view.json", "w") as f:
    json.dump(out, f, indent=2, default=str)