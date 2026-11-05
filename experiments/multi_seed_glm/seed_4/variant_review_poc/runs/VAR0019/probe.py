"""Custom probe for VAR0019 chr22:23941275 G>T.

Views the raw reads (tumor + normal) at and around the locus to judge
read-level artifact signatures that the default report does not expose:
- per-read mismatch position list (from MD tag) for alt reads, esp MAPQ0
- mate pair info for alt reads
- neighborhood pileup consensus (±100bp) to spot indels/other-mismatch clusters
- strand/fragment structure
"""
import os
import sys
import json
import collections

sys.path.insert(
    0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts"
)
import pysam  # noqa: E402
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr22", 23941275, "G", "T"
ZPOS = POS - 1  # 0-based

out = {}

for tag, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    # ---- 1) all reads overlapping the exact site: full detail
    reads = []
    for r in bam.fetch(CHROM, ZPOS, ZPOS + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        try:
            rpos = r.get_reference_positions(full_length=True)
        except Exception:
            rpos = r.get_reference_positions()
        idx = None
        for i, p in enumerate(rpos or []):
            if p == ZPOS:
                idx = i
                break
        if idx is None:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        base = seq[idx] if seq and idx < len(seq) else None
        bq = int(quals[idx]) if quals is not None and idx < len(quals) else None
        md = r.get_tag("MD") if r.has_tag("MD") else None
        # first / last aligned reference positions and distance from site
        refs = [p for p in (rpos or []) if p is not None]
        d5 = ZPOS - refs[0]
        d3 = refs[-1] - ZPOS
        readlen = len(r.query_sequence) if r.query_sequence else None
        reads.append(
            dict(
                name=r.query_name,
                flag=r.flag,
                mapq=r.mapping_quality,
                mate_mapq=r.get_tag("MQ") if r.has_tag("MQ") else None,
                mate_pos=r.next_reference_start,
                strand="-" if r.is_reverse else "+",
                base=base,
                bq=bq,
                nm=r.get_tag("NM") if r.has_tag("NM") else None,
                md=md,
                cigar=r.cigarstring,
                idx=idx,  # 0-based offset in read
                d5=d5,
                d3=d3,
                readlen=readlen,
                start=r.reference_start,
                insize=r.infer_read_length(),
                is_dup=r.is_duplicate,
            )
        )
    # ---- 2) neighborhood consensus: majority base per position +/-100
    win = 100
    prof = {}
    for r in bam.fetch(CHROM, ZPOS - win, ZPOS + win + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        rpos = r.get_reference_positions(full_length=True) or []
        seq = r.query_sequence
        quals = r.query_qualities
        for i, p in enumerate(rpos):
            if p is None or seq is None or i >= len(seq):
                continue
            b = seq[i]
            q = int(quals[i]) if quals is not None and i < len(quals) else 0
            if q < 15:
                continue
            d = prof.setdefault(p, collections.Counter())
            d[b] += 1
    mism = {}
    for p in sorted(prof):
        c = prof[p]
        tot = sum(c.values())
        top, n = c.most_common(1)[0]
        if tot >= 10 and top != REF and p >= ZPOS - win and p <= ZPOS + win:
            mism[p - ZPOS + 1] = f"{top}:{n}/{tot}"
        elif tot >= 10 and top == REF and p == ZPOS:
            pass
    # alt-base counts across window relative to majority-consensus REF==G only at site;
    # for the site specifically, majority may be G (ref)
    cov_site = sum(prof.get(ZPOS, {}).values())
    mism_sites = len(mism)
    out[tag] = dict(
        reads_at_site=reads,
        n_reads_site=len(reads),
        coverage_site=cov_site,
        neighborhood_nonconsensus_positions=mism,
        n_nonconsensus_positions=mism_sites,
    )
    bam.close()

print(json.dumps(out, indent=1, default=str))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_out.json"), "w") as f:
    json.dump(out, f, indent=1, default=str)