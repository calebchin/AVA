#!/usr/bin/env python
"""Supplement to VAR0095_extractor.py: NM distribution over ALL primary reads at the
locus (so the alt read's NM=8 can be judged against the local population), plus the
alt read's full record (CIGAR, per-base qualities around the site, mate info)."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr14", 28467333, "A", "G"
POS0 = POS1 - 1

def collect(bam, tag):
    nms, ref_nms, other = [], [], []
    alt_full = None
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            nm = aln.get_tag("NM") if aln.has_tag("NM") else None
            if nm is not None:
                nms.append(int(nm))
                if base == REF:
                    ref_nms.append(int(nm))
            if base == ALT and alt_full is None:
                seq = aln.query_sequence
                quals = aln.query_qualities
                alt_full = dict(
                    name=aln.query_name, strand="-" if aln.is_reverse else "+",
                    mapq=int(aln.mapping_quality), cigar=aln.cigarstring,
                    nm=int(nm) if nm is not None else None,
                    ref_start=aln.reference_start + 1, ref_end=aln.reference_end,
                    qpos=qpos, read_len=aln.query_length,
                    bq_at_site=int(quals[qpos]) if quals is not None else None,
                    bq_window=[int(q) for q in quals[max(0, qpos - 5):qpos + 6]] if quals is not None else None,
                    seq_window=seq[max(0, qpos - 5):qpos + 6] if seq else None,
                    mismatches_vs_ref=list(aln.get_aligned_pairs(with_seq=True))[:0],  # placeholder
                    tags={t: aln.get_tag(t) for t in ["NM", "MQ", "RQ", "PG"] if aln.has_tag(t)},
                    start=aln.reference_start + 1, mate_start=None,
                )
                if aln.has_tag("SA"):
                    alt_full["SA"] = aln.get_tag("SA")
                mate = None
                try:
                    mate = bam.mate(aln)
                except (ValueError, OSError):
                    mate = None
                if mate is not None:
                    alt_full["mate_start"] = mate.reference_start + 1
                    alt_full["mate_is_rev"] = mate.is_reverse
                    mq = mate.get_tag("MQ") if mate.has_tag("MQ") else None
                    alt_full["mate_mapq"] = int(mq) if mq is not None else int(mate.mapping_quality)
            elif base and base not in (REF, ALT):
                other.append(base)
    return dict(tag=tag, nm_dist=collections.Counter(nms).most_common(),
                ref_nm_median=(sorted(ref_nms)[len(ref_nms)//2] if ref_nms else None),
                ref_nm_max=(max(ref_nms) if ref_nms else None),
                n_with_nm=len(nms), other_bases=collections.Counter(other).most_common(),
                alt_full=alt_full)

bt = bam_access.open_tumor()
t = collect(bt, "tumor"); bt.close()
bn = bam_access.open_normal()
n = collect(bn, "normal"); bn.close()
out = {k: v for k, v in {"tumor": t, "normal": n}.items()}
print(json.dumps(out, indent=2, default=str))