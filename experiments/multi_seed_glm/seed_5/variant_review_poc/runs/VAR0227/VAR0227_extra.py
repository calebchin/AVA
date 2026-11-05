#!/usr/bin/env python
"""Extra derived features for VAR0227 (my modified analysis; separate from the shared extractor).

Adds:
  - background NM distribution of REF reads (is alt NM=1-2 elevated vs ref?)
  - per-read secondary mismatches in a window around the locus (shared haplotype/misalignment motif?)
  - relative read position of the variant base
  - alt vs ref read start-position distribution
"""
import os, sys, json, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr14", 21068745, "G", "A"
POS0 = POS1 - 1
WIN = 15  # bp window each side for secondary mismatch comparison


def read_pileup(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            rows.append(pr)
    return rows


def read_detail(pr):
    aln = pr.alignment
    qpos = pr.query_position
    out = dict(read_id=aln.query_name, is_rev=aln.is_reverse, mapq=aln.mapping_quality,
               ref_start=int(aln.reference_start), dup=aln.is_duplicate,
               sec=aln.is_secondary, supp=aln.is_supplementary,
               qlen=aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None),
               qpos=qpos, base=None, bq=None)
    if qpos is not None and aln.query_sequence is not None:
        out["base"] = aln.query_sequence[qpos].upper()
        out["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
    return out


def secondary_mismatch_sites(aln, win=WIN):
    """Set of reference positions (0-based) in [POS0-win, POS0+win] where the read's base
    disagrees with the reference. Uses the reference sequence pulled from the bam header ref."""
    locs = set()
    try:
        refseq = aln.get_reference_sequence()
    except Exception:
        refseq = ""
    if not refseq:
        return locs
    for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
        if qpos is None or rpos is None or aln.query_sequence is None:
            continue
        if abs(rpos - POS0) > win or rpos == POS0:
            continue
        rb = refseq[rpos - aln.reference_start].upper() if 0 <= rpos - aln.reference_start < len(refseq) else None
        qb = aln.query_sequence[qpos].upper()
        if rb and qb != rb:
            locs.add(rpos)
    return locs


def summarize(tag, bam):
    rows = read_pileup(bam)
    dets = [read_detail(pr) for pr in rows]
    dets = [d for d in dets if not (d["dup"] or d["sec"] or d["supp"]) and d["qpos"] is not None]
    ref_d = [d for d in dets if d["base"] == REF]
    alt_d = [d for d in dets if d["base"] == ALT]
    # background NM for ref reads via secondary mismatch count in window
    def wmm(d_list):
        pr_by_name = {}
        return d_list
    prs = [pr for pr in rows]
    info = []
    for pr, d in zip([pr for pr in rows], dets):
        aln = pr.alignment
        nm = aln.get_tag("NM") if aln.has_tag("NM") else None
        info.append((d, nm, secondary_mismatch_sites(aln) if d["base"] in (REF, ALT) else None))
    ref_info = [(d, nm, mm) for d, nm, mm in info if d["base"] == REF]
    alt_info = [(d, nm, mm) for d, nm, mm in info if d["base"] == ALT]
    ref_nm = [nm for _, nm, _ in ref_info if nm is not None]
    ref_wmm = [len(mm) for _, _, mm in ref_info]
    alt_nm = [nm for _, nm, _ in alt_info if nm is not None]
    alt_wmm = [len(mm) for _, _, mm in alt_info]
    # shared mismatch sites among alt reads
    site_counts = collections.Counter()
    for _, _, mm in alt_info:
        if mm:
            site_counts.update(mm)
    relpos = [(d["qpos"] + 1) / d["qlen"] for d in alt_d if d["qlen"]]
    rep = dict(
        sample=tag,
        ref_n=len(ref_d), alt_n=len(alt_d),
        ref_nm=dict(n=len(ref_nm), mean=round(st.mean(ref_nm), 3) if ref_nm else None,
                    med=st.median(ref_nm) if ref_nm else None, max=max(ref_nm) if ref_nm else None,
                    dist=dict(sorted(collections.Counter(ref_nm).items()))),
        alt_nm=dict(dist=dict(sorted(collections.Counter(alt_nm).items())) if alt_nm else {}),
        ref_wmm=dict(n=len(ref_wmm), mean=round(st.mean(ref_wmm), 3) if ref_wmm else None,
                     med=st.median(ref_wmm) if ref_wmm else None, max=max(ref_wmm) if ref_wmm else None,
                     nonzero=sum(1 for x in ref_wmm if x > 0)),
        alt_wmm=dict(n=len(alt_wmm), mean=round(st.mean(alt_wmm), 3) if alt_wmm else None,
                     med=st.median(alt_wmm) if alt_wmm else None, max=max(alt_wmm) if alt_wmm else None,
                     nonzero=sum(1 for x in alt_wmm if x > 0)),
        alt_secondary_mismatch_sites={f"{CHROM}:{k+1}": v for k, v in site_counts.most_common(10)},
        alt_relpos=dict(n=len(relpos), min=round(min(relpos), 3) if relpos else None,
                        max=round(max(relpos), 3) if relpos else None,
                        mean=round(st.mean(relpos), 3) if relpos else None),
        alt_read_ids=[d["read_id"] for d in alt_d],
        ref_start_spread=dict(alt_starts=[d["ref_start"] for d in alt_d],
                              alt_mates_fwd=sum(1 for d in alt_d if not d["is_rev"]),
                              alt_mates_rev=sum(1 for d in alt_d if d["is_rev"])),
    )
    return rep


out = {}
bt = bam_access.open_tumor()
out["tumor_extra"] = summarize("tumor", bt); bt.close()
bn = bam_access.open_normal()
out["normal_extra"] = summarize("normal", bn); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0227/extra_features.json", "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))