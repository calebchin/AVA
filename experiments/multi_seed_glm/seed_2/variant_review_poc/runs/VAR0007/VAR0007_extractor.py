#!/usr/bin/env python
"""Custom deep-dive for VAR0007 chr13:23686766 G>A (modified copy of the shared extractor).

Changed vs shared script (additions only; shared script untouched):
  - full read-level detail for every mapped read at the site: QNAME, mate start,
    insert size, read1/read2, qpos, CIGAR
  - fragment-level view of the 2 alt reads (same QNAME = one DNA molecule?)
  - consensus-based neighborhood profile: per-position non-consensus counts over
    +/-100bp (no external reference needed; MD/REF not present in these BAMs)
"""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POSC = "chr13", 23686766 - 1
out = {}

def locus_reads(bam):
    recs = []
    for col in bam.pileup(CHROM, POSC, POSC + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
      if col.reference_pos != POSC:
          continue
      for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        q = pr.query_position
        if q is None:
            recs.append(dict(name=aln.query_name, flag=aln.flag, base="<del/skip>", mapq=aln.mapping_quality))
            continue
        seq = aln.query_sequence or ""
        quals = aln.query_qualities
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        recs.append(dict(
            name=aln.query_name, flag=aln.flag, rev=aln.is_reverse,
            base=seq[q].upper() if seq else None,
            bq=(int(quals[q]) if quals is not None and q < len(quals) else None),
            mapq=int(aln.mapping_quality), qpos=q, qlen=len(seq),
            ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
            tlen=int(aln.template_length), is_r1=bool(aln.is_read1), is_r2=bool(aln.is_read2),
            mate_start=int(aln.next_reference_start), mate_rev=bool(aln.mate_is_reverse),
            proper=bool(aln.is_proper_pair), nm=nm, cigar=aln.cigarstring))
    return recs

def neighborhood(bam, half=100):
    counts, cons, npos = collections.defaultdict(collections.Counter), {}, 0
    for aln in bam.fetch(CHROM, POSC - half, POSC + half + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        seq = aln.query_sequence
        if not seq or aln.query_qualities is None:
            continue
        qs, qu = seq.upper(), aln.query_qualities
        for q, r in aln.get_aligned_pairs(matches_only=True):
            if r is None or q is None or not (POSC - half <= r <= POSC + half):
                continue
            if qu[q] < 20:
                npos += 0  # keep low-quality bases in view but flagged by bq
            counts[r][qs[q]] += 1
    profile = {}
    for r in sorted(counts):
        c = counts[r]
        cons[r], tot = c.most_common(1)[0][0], sum(c.values())
        profile[r] = dict(consensus=cons[r], total=tot,
                          **{b: n for b, n in c.items() if n != c.most_common(1)[0][1]} or {"_": 0})
    return profile

out["tumor_locus"] = locus_reads(bam_access.open_tumor())
out["normal_locus"] = locus_reads(bam_access.open_normal())

t_alt = [r for r in out["tumor_locus"] if r["base"] == "A"]
qnames = collections.defaultdict(list)
for r in t_alt:
    qnames[r["name"]].append(r)
out["tumor_alt_reads"] = t_alt
out["tumor_alt_same_qname_groups"] = {k: len(v) for k, v in qnames.items()}
out["tumor_alt_fragment"] = [
    dict(start=min(x["ref_start"], x["mate_start"]) if x["proper"] else x["ref_start"],
         tlen=x["tlen"], name=x["name"], r1=x["is_r1"], r2=x["is_r2"]) for x in t_alt]

# neighborhood: alt-A (or other non-consensus) support at nearby positions, tumor only
nb = neighborhood(bam_access.open_tumor())
out["tumor_nonconsensus_positions"] = {r: v for r, v in nb.items() if len(v) > 3}  # >3 keys => non-consensus bases present
print(json.dumps(out, indent=1, default=str))