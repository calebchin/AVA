#!/usr/bin/env python
"""VAR0103 extra read-level checks (my own, non-shared).

1. Identity of alt-supporting tumor reads: qname, flags, mate coords, insert size,
   overlap-with-mate -> are the 2 alt reads independent molecules or duplicated mates?
2. Full alignment (MD) of alt reads: where are the other mismatches (context)?
3. Local window pileup (~-/+20bp) in tumor & normal: neighboring base mismatches that
   could indicate a locally misaligned region.
4. Normal: any A-reads at all with min_base_quality=0 (sub-threshold alt leakage).
"""
import sys, os, json
SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access
import pysam

chrom, pos1 = "chr4", 66898924
pos0 = pos1 - 1
out = {}

def fetch_pair(bam):
    it = bam.fetch(chrom, pos0, pos0 + 1)
    return [r for r in it]

def describe(r):
    return dict(
        qname=r.query_name, flag=r.flag, is_read1=r.is_read1, is_rev=r.is_reverse,
        ref_start=r.reference_start + 1, ref_end=r.reference_end,
        mapq=r.mapping_quality, cigar=r.cigarstring,
        mate_start=(r.next_reference_start + 1) if r.next_reference_start > 0 else None,
        mate_chr=r.next_reference_id,
        tlen=r.template_length, insert_abs=abs(r.template_length),
        is_dup=r.is_duplicate, is_prov=r.is_proper_pair,
        nm=(lambda: (r.get_tag("NM") if r.has_tag("NM") else None))(),
        length=(r.query_length if r.query_length else None),
    )

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = fetch_pair(bam)
    alt_reads, ref_reads = [], []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        # find query position at pos0
        qpos = r.get_reference_positions().count  # placeholder
        seq = r.query_sequence
        try:
            pairs = r.get_aligned_pairs(matches_only=False)
        except Exception:
            pairs = []
        base = None
        for p, q in pairs:
            if p == pos0 and q is not None:
                base = seq[q].upper()
                break
        if base is None:
            continue
        rec = describe(r)
        rec["base"] = base
        if base == "A":
            alt_reads.append(rec)
        else:
            ref_reads.append(rec)
    out[label] = dict(
        n_primary=len(ref_reads) + len(alt_reads),
        alt_reads=alt_reads,
        n_ref=len(ref_reads),
    )
    bam.close()

# Reference bases via fetch().fasta-like: use bam.get_reference_sequence? pysam may not have fasta.
# Instead use MD tag on each read to derive ref base & mismatches.
def md_profile(bam, label):
    win_lo, win_hi = pos0 - 25, pos0 + 25
    per_pos = {}
    nreads = {}
    alt_mds = []
    for r in bam.fetch(chrom, win_lo, win_hi):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        try:
            md = r.get_tag("MD")
        except KeyError:
            md = None
        # rebuild ref bases along this read
        aligned = r.get_aligned_pairs(matches_only=True)  # (refpos, qpos)
        seq = r.query_sequence
        quals = r.query_qualities
        for rp, qp in aligned:
            if win_lo <= rp < win_hi:
                per_pos.setdefault(rp, {"base_counts": {}, "n": 0})
                b = seq[qp].upper()
                per_pos[rp]["base_counts"][b] = per_pos[rp]["base_counts"].get(b, 0) + 1
                per_pos[rp]["n"] += 1
        if md is not None:
            nreads["has_md"] = nreads.get("has_md", 0) + 1
        if (r.reference_start <= pos0 < (r.reference_end or 0)) and md is not None:
            alt_mds.append(dict(qname=r.query_name, is_rev=r.is_reverse, md=md,
                                read=(seq[:60] + "...")))
    return per_pos, alt_mds

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    per_pos, alt_mds = md_profile(bam, label)
    # determine ref base at pos0 as majority base among all reads there
    maj = None
    if pos0 in per_pos:
        maj = max(per_pos[pos0]["base_counts"].items(), key=lambda kv: kv[1])[0]
    window_mismatch = {}
    for rp, d in sorted(per_pos.items()):
        counts = {k: v for k, v in d["base_counts"].items() if k != maj or rp == pos0}
        non_maj = sum(v for k, v in d["base_counts"].items() if k != maj)
        if non_maj > 0:
            window_mismatch[rp + 1] = dict(n=d["n"], counts=d["base_counts"])
    out.setdefault("window", {})[label] = dict(
        ref_base_major=maj,
        at_site=per_pos.get(pos0, {}).get("base_counts"),
        alt_read_md=alt_mds,
        nonmajor_positions=window_mismatch,
    )
    bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json"), "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))