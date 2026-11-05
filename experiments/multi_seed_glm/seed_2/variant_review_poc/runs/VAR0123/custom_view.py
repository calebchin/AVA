#!/usr/bin/env python
"""Custom read-level view for VAR0123 (my modified/local copy; shared script untouched).

Extra features beyond the shared extractor:
  - per-alt-read: full mismatch positions w.r.t. the reference pileup consensus,
    alt-base offset within read, CIGAR, mate base at the same locus
  - nearby indels (I/D CIGAR ops) within +/-15 bp among alt reads and all reads
  - clustered mismatches near the variant position among alt reads
  - fragment overlap check: do both mates of a fragment span the locus (double-count risk)
"""
import json, os, sys, collections
import pysam

SHARED = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0123/custom_view.json"

sys.path.insert(0, SHARED)
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS1, REF, ALT = "chr12", 65861040, "T", "A"
POS0 = POS1 - 1

def cigar_ops(aln):
    return list(aln.cigartuples or [])

def aligned_pairs(aln):
    return aln.get_aligned_pairs(matches_only=True, with_seq=False)

def sample_view(bam):
    # pass 1: consensus ref base + depth around locus, gather all reads at site
    reads = []
    for rr in bam.fetch(CHROM, POS0 - 60, POS0 + 60):
        if rr.is_secondary or rr.is_supplementary:
            continue
        reads.append(rr)
    at_site = []
    for rr in reads:
        if rr.reference_start <= POS0 < rr.reference_end:
            at_site.append(rr)
    # consensus ref base across window per position (majority of aligned bases)
    win = {}
    for p in range(POS0 - 60, POS0 + 60):
        cols = collections.Counter()
        for rr in at_site if abs(p - POS0) <= 1 else reads:
            pr = rr.get_aligned_pairs(matches_only=False)
        # cheaper: use pileup per position below
    # use pileup for window consensus
    consensus = {}
    for col in bam.pileup(CHROM, POS0 - 40, POS0 + 40, truncate=False, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        c = collections.Counter()
        for pr in col.pileups:
            q = pr.query_position
            if q is None or pr.alignment.query_sequence is None:
                continue
            if pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_duplicate:
                continue
            c[pr.alignment.query_sequence[q].upper()] += 1
        if c:
            consensus[col.reference_pos] = c.most_common(1)[0][0]

    alt_reads = []
    for rr in at_site:
        qpos = None
        al = rr.get_aligned_pairs(matches_only=True)
        for qp, rp in al:
            if rp == POS0:
                qpos = qp
        if qpos is None:
            continue
        base = rr.query_sequence[qpos].upper()
        if base != ALT:
            continue
        # mismatches vs consensus along this read within the window
        mm = []
        for qp, rp in al:
            if rp is None or not (POS0 - 40 <= rp < POS0 + 40):
                continue
            b = rr.query_sequence[qp].upper()
            cons = consensus.get(rp)
            if cons and b != cons:
                mm.append((rp, b, cons))
        ind = []
        rpos = rr.reference_start
        for op, l in cigar_ops(rr):
            if op in (0, 7, 8):
                rpos += l
            elif op == 1:
                if abs(rpos - POS0) <= 15:
                    ind.append(dict(kind="I", length=l, at=rpos))
            elif op == 2:
                if abs(rpos - POS0) <= 15:
                    ind.append(dict(kind="D", length=l, at=rpos))
                rpos += l
        mate = None
        try:
            if rr.next_reference_start >= 0 and rr.next_reference_name is not None:
                m = None
                for cand in bam.fetch(rr.next_reference_name, rr.next_reference_start, rr.next_reference_start + 1):
                    if cand.query_name == rr.query_name and cand.is_read2 != rr.is_read2:
                        m = cand
                        break
                if m is not None and m.reference_start <= POS0 < m.reference_end:
                    mq2 = None
                    for qp, rp in m.get_aligned_pairs(matches_only=True):
                        if rp == POS0:
                            mq2 = m.query_sequence[qp].upper()
                    mate = dict(spans_site=True, mate_base_at_site=mq2, mapq=int(m.mapping_quality),
                                is_rev=bool(m.is_reverse))
                elif m is not None:
                    mate = dict(spans_site=False, mate_base_at_site=None, mapq=int(m.mapping_quality),
                                is_rev=bool(m.is_reverse))
        except Exception:
            mate = dict(error=True)
        alt_reads.append(dict(
            name=rr.query_name, is_rev=bool(rr.is_reverse), read_len=(rr.query_length or 0),
            qpos_in_read=qpos, base=base, bq=int(rr.query_qualities[qpos]), mapq=int(rr.mapping_quality),
            ref_start=int(rr.reference_start), cigar=rr.cigarstring,
            nm=(int(rr.get_tag("NM")) if rr.has_tag("NM") else None),
            mismatches_in_window=mm, n_mm_near_pos=sum(1 for rp, b, c in mm if abs(rp - POS0) <= 10),
            indels_near=ind, mate=mate,
            dup=rr.is_duplicate, dist_to_ends=(qpos, (rr.query_length or 0) - 1 - qpos),
        ))
    # background NM among ref reads at site
    nms_ref = []
    for rr in at_site:
        qp = None
        for q, rp in rr.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qp = q
        if qp is None:
            continue
        if rr.query_sequence[qp].upper() != REF:
            continue
        nms_ref.append(int(rr.get_tag("NM")) if rr.has_tag("NM") else None)
    nms_ref = [v for v in nms_ref if v is not None]
    return dict(depth=len(at_site), alt_reads=alt_reads, ref_nm_bg=nms_ref)

out = {}
tb = open_tumor(); out["tumor"] = sample_view(tb); tb.close()
nb = open_normal(); out["normal"] = sample_view(nb); nb.close()
out["meta"] = dict(locus=f"{CHROM}:{POS1}", change=f"{REF}>{ALT}",
                   mods="custom copy: per-read mismatch/indel/mate context, read placement")
with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))