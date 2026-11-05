#!/usr/bin/env python
"""Custom probe for VAR0307 chr3:127405597 A>C.

Additional views beyond the shared extractor (which this file is a modified copy of):
  1. Per-position base composition in a +/-20bp window (tumor + normal): detects a
     run of mismatched positions (haplotype/misalignment artifact) vs a clean single-SNV signal.
  2. Indels (I/D/skip) within +/-10bp per sample.
  3. Where the extra mismatches (NM>1) fall on tumor alt reads, in a +/-25bp window.
  4. Low-stringency alt scan in the normal (any non-ref base at all).
  5. Read-length and clipping context of tumor reads at the site.
"""
import json, os, sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr3", 127405597
POS0 = POS1 - 1
REF, ALT = "A", "C"
WIN = 20   # window for per-position composition
NMWIN = 25 # window for extra-mismatch localisation

def per_position(bam, tag):
    out = {}
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (POS0 - WIN <= p <= POS0 + WIN):
            continue
        cnt = collections.Counter()
        nreads = 0
        indel = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                indel += 1
                continue
            if aln.query_sequence is None:
                continue
            cnt[aln.query_sequence[qpos].upper()] += 1
            nreads += 1
        out[p + 1] = dict(n=nreads, counts=dict(cnt), indel_or_gap_reads=indel)
    return out

def indel_ops(bam, tag):
    found = []
    for aln in bam.fetch(CHROM, POS0 - 10, POS0 + 11):
        if aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
            continue
        if not aln.cigartuples:
            continue
        refpos = aln.reference_start
        for op, l in aln.cigartuples:
            if op in (0, 7, 8):
                refpos += l
            elif op in (2, 3):  # D or N
                if abs(refpos - POS0) <= 10:
                    found.append(dict(pos=refpos + 1, op=("D" if op == 2 else "N"), len=l,
                                      mapq=aln.mapping_quality))
                refpos += l
            elif op == 1:  # I
                qstart = refpos - aln.reference_start  # approximate
                if abs(refpos - POS0) <= 10:
                    found.append(dict(pos=refpos + 1, op="I", len=l,
                                      mapq=aln.mapping_quality))
            elif op == 4:
                pass
    return found

def extra_mismatch_positions(bam, tag):
    """For primary, non-dup reads with NM>=1, map query mismatches vs reference in
    a +/-25bp window around the locus using get_aligned_pairs / query_sequence."""
    res = []
    for aln in bam.fetch(CHROM, POS0 - NMWIN, POS0 + NMWIN + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None or aln.is_unmapped:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            continue
        if nm < 1:
            continue
        at_loc = False
        mism = []
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp is None or qp is None:
                continue
            if rp == POS0:
                at_loc = True
            if abs(rp - POS0) <= NMWIN:
                q = aln.query_sequence[qp].upper()
                r = pysam.FastqProxy  # placeholder, avoid
                del r
                mism.append((rp + 1, q))
        if any((rp == POS1) for rp, q in mism):
            pass
        res.append(dict(mapq=aln.mapping_quality, nm=nm, at_loc=at_loc,
                        mism_in_window=mism))
    return res

def normal_any_alt(bam, tag):
    cnt = collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            qpos = pr.query_position
            if qpos is None:
                cnt["<gap>"] = 1
                continue
            if aln.query_sequence is None:
                continue
            cnt[aln.query_sequence[qpos].upper()] += 1
    return dict(cnt)

def clipping_context(bam, tag):
    out = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        cig = aln.cigartuples or []
        lead = cig[0][1] if cig and cig[0][0] == 4 else 0
        trail = cig[-1][1] if cig and cig[-1][0] == 4 else 0
        out.append(dict(mapq=aln.mapping_quality, qlen=aln.query_length,
                        clip=(lead, trail)))
    return out

report = dict(variant_id="VAR0307", locus=f"{CHROM}:{POS1}", note="custom probe")
bt = bam_access.open_tumor()
bn = bam_access.open_normal()

report["tumor_positions"] = per_position(bt, "tumor")
report["normal_positions"] = per_position(bn, "normal")
report["tumor_indels_near"] = indel_ops(bt, "tumor")
report["normal_indels_near"] = indel_ops(bn, "normal")
report["tumor_extra_mismatch_reads"] = extra_mismatch_positions(bt, "tumor")
report["normal_base_composition_at_locus"] = normal_any_alt(bn, "normal")
report["tumor_clipping"] = clipping_context(bt, "tumor")
report["normal_clipping"] = clipping_context(bn, "normal")

bt.close(); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0307/custom_probe.json", "w") as fh:
    json.dump(report, fh, indent=2)

# --- console summary ---
def summarize_positions(tag, posmap):
    print(f"--- {tag} per-position +/-{WIN}bp ---")
    for p in sorted(posmap):
        d = posmap[p]
        marker = " <== LOCUS" if p == POS1 else ""
        print(f"  {p}: n={d['n']} {d['counts']} gaps={d['indel_or_gap_reads']}{marker}")

summarize_positions("TUMOR", report["tumor_positions"])
summarize_positions("NORMAL", report["normal_positions"])
print("TUMOR indels near:", report["tumor_indels_near"])
print("NORMAL indels near:", report["normal_indels_near"])
mm = report["tumor_extra_mismatch_reads"]
n_reads_with_extra = sum(1 for r in mm if r["nm"] > 1)
alt_pos_counter = collections.Counter()
for r in mm:
    for rp, q in r["mism_in_window"]:
        if rp != POS1:
            alt_pos_counter[(rp, q)] += 1
print(f"TUMOR reads scanned: {len(mm)}; with NM>1: {n_reads_with_extra}")
print("TUMOR off-locus mismatch (pos,base) counts in +/-25bp:",
      dict(sorted(alt_pos_counter.items())))
print("NORMAL base counts at locus:", report["normal_base_composition_at_locus"])
cl = collections.Counter(tuple(d["clip"]) for d in report["tumor_clipping"])
print("TUMOR clipping (lead,trail):", dict(cl))