#!/usr/bin/env python
"""VAR0126 supplementary read-level views (private copy; read-only use of shared bam_access).

Derives extra features beyond extract_pileup_features.py:
  - local mismatch context: per-read NM / mismatch positions within +/-25bp of the locus,
    for ALL reads at the site (ref and alt), to detect a locally misaligned / noisy region
  - fragment-level support: alt reads grouped by (ref_start, strand) pairs -> independent
    molecular fragments; also read1/read2 flag balance
  - read-position distribution: alt vs ref qpos histograms (uniformity of alt across read body)
  - neighborhood indel/softclip burden within +/-25bp window (both samples)
  - normal: full base composition at the locus (any sub-clonal alt signal)
"""
import json, os, sys, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr13", 32740726, "C", "T"
POS0 = POS1 - 1
FLANK = 25
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0126/evidence.json"


def parse_md(aln):
    """Tokenize the MD tag of a read.

    Returns None when MD is absent, else dict with 1-based genome positions of
    mismatches and of deleted reference bases."""
    try:
        md = str(aln.get_tag("MD"))
    except KeyError:
        return None
    r = aln.reference_start + 1
    mism, dels = [], []
    num = ""
    i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        r += int(num) if num else 0
        num = ""
        if c == "^":
            i += 1
            d = ""
            while i < len(md) and md[i].isalpha():
                d += md[i]; i += 1
            dels.extend(range(r, r + len(d)))
            r += len(d)
            continue
        if c.isalpha():
            mism.append(r)
            r += 1
            i += 1
        else:
            i += 1
    return dict(mism=mism, dels=dels)


def scan(bam):
    site_reads, flank_indel_reads, flank_softclip_reads = [], 0, 0
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if qpos is not None else None
            bq = int(aln.query_qualities[qpos]) if qpos is not None and aln.query_qualities else None
            qlen = aln.query_length or len(aln.query_sequence)
            # local mismatch positions vs ref within flank window (from MD tag)
            mdp = parse_md(aln)
            if mdp is None:
                mism = None
            else:
                mism = [p for p in mdp["mism"] if POS0 - FLANK <= p <= POS0 + FLANK and p != POS1]
            nm = None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                pass
            site_reads.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                read1=bool(aln.is_read1), read2=bool(aln.is_read2),
                qpos=qpos, qlen=qlen, end_dist=(min(qpos, qlen - 1 - qpos) if qpos is not None else None),
                nm=nm, n_local_mism=len(mism), local_mism_positions=mism, is_dup=bool(aln.is_duplicate),
                ref_start=int(aln.reference_start), mate_tid=aln.next_reference_id,
                mate_pos=int(aln.next_reference_start) if aln.next_reference_id >= 0 else None,
            ))
    # neighborhood indel / softclip burden in +/-FLANK
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            cigars = aln.cigartuples or []
            if any(op == 2 and l >= 2 for op, l in cigars):
                flank_indel_reads += 1
            if any(op == 4 and l >= 5 for op, l in cigars):
                flank_softclip_reads += 1
    return site_reads, flank_indel_reads, flank_softclip_reads


def summarize(bam, label):
    reads, flank_indels, flank_softclips = scan(bam)
    prim = reads
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]
    oth = [r for r in prim if r["base"] not in (REF, ALT)]
    # fragment-level: group alt reads by (ref_start, strand) -- a true independent fragment
    # contributes at most one read of each orientation at this locus
    import collections
    frags = collections.Counter((r["ref_start"], r["rev"]) for r in alt)
    n_frag_groups = len(frags)
    max_per_group = max(frags.values()) if frags else 0
    read12 = {"read1": sum(1 for r in alt if r["read1"]), "read2": sum(1 for r in alt if r["read2"]),
              "neither": sum(1 for r in alt if not r["read1"] and not r["read2"])}
    # paired-off fragments: alt reads whose mate maps discordantly
    alt_mate_tid = set(r["mate_tid"] for r in alt)
    frag_size_hist = sorted(collections.Counter(frags.values()).items())
    # qpos histogram: alt vs ref read-body position (normalized to fraction of read)
    def qfrac(rs):
        return [round(r["qpos"] / r["qlen"], 2) for r in rs if r["qpos"] is not None and r["qlen"]]
    af, rf = qfrac(alt), qfrac(ref)
    # local mismatch burden of ref reads (region noise baseline)
    ref_nm = [r["nm"] for r in ref if r["nm"] is not None]
    ref_local = [r["n_local_mism"] for r in ref]
    alt_local = [r["n_local_mism"] for r in alt]
    basecomp = collections.Counter(r["base"] for r in prim)
    out = dict(
        sample=label, depth=len(prim), basecomp={k: v for k, v in sorted(basecomp.items())},
        alt_n=len(alt), alt_reads_with_local_extra_mismatch=sum(1 for x in alt_local if x > 0),
        alt_local_mismatch_max=max(alt_local) if alt_local else None,
        ref_frac_reads_with_local_extra_mismatch=round(sum(1 for x in ref_local if x > 0) / len(ref), 3) if ref else None,
        ref_local_mismatch_max=max(ref_local) if ref_local else None,
        ref_nm_median=st.median(ref_nm) if ref_nm else None, ref_nm_max=max(ref_nm) if ref_nm else None,
        alt_nm_median=st.median([r["nm"] for r in alt if r["nm"] is not None]) if alt else None,
        alt_nm_max=max([r["nm"] for r in alt if r["nm"] is not None]) if alt else None,
        alt_frag_groups=n_frag_groups, alt_frag_groups_n50=max_per_group, alt_frag_size_hist=frag_size_hist,
        alt_read1_read2=read12,
        alt_qfrac_hist=collections.Counter(af), ref_qfrac_hist=dict(sorted(collections.Counter(rf).items())),
        flank_window_bp=FLANK, flank_reads_with_indel=flank_indels, flank_reads_with_softclip5=flank_softclips,
        alt_refstarts_sorted=sorted(set(r["ref_start"] for r in alt)),
    )
    return out


bt = bam_access.open_tumor()
bn = bam_access.open_normal()
rep = {"variant_id": "VAR0126", "locus": f"{CHROM}:{POS1}", "extra_views": [summarize(bt, "tumor"), summarize(bn, "normal")]}
bt.close(); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0126/evidence_extra.json", "w") as fh:
    json.dump(rep, fh, indent=2)
ev = json.load(open(OUT))
ev["extra_views"] = rep["extra_views"]
with open(OUT, "w") as fh:
    json.dump(ev, fh, indent=2)

for s in rep["extra_views"]:
    print(f"== {s['sample']} depth={s['depth']} basecomp={s['basecomp']}")
    print(f"   altN={s['alt_n']} alt_reads_with_extra_local_mismatch={s['alt_reads_with_local_extra_mismatch']} "
          f"alt_local_max={s['alt_local_mismatch_max']} ref_frac_local_extra_mismatch={s['ref_frac_reads_with_local_extra_mismatch']} "
          f"ref_local_max={s['ref_local_mismatch_max']} refNM(med/max)={s['ref_nm_median']}/{s['ref_nm_max']} "
          f"altNM(med/max)={s['alt_nm_median']}/{s['alt_nm_max']}")
    print(f"   fragGroups={s['alt_frag_groups']} groupsN50={s['alt_frag_groups_n50']} sizeHist={dict(s['alt_frag_size_hist'])} read12={s['alt_read1_read2']}")
    print(f"   altQfrac={dict(s['alt_qfrac_hist'])}")
    print(f"   flank(+/-{s['flank_window_bp']}bp): reads_with_indel={s['flank_reads_with_indel']} reads_with_softclip>=5={s['flank_reads_with_softclip5']}")