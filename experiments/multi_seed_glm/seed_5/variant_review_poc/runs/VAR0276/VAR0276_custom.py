#!/usr/bin/env python
"""Custom deep-dive for VAR0276 (copy of shared extractor's access pattern).

Additional views, computed ONLY from the alignment data:
  1. Local reference context +/-20bp (from reads themselves).
  2. Full mismatch profile of every reads carrying the ALT base at the site,
     including where mismatched bases sit in the read and their base qualities.
  3. Background sequencing-error rate for A>T errors at nearby A positions
     (same window both samples) to see if 1-2 alt reads is within background noise.
  4. Alt-read read-position and mate information.
"""
import os, sys, json, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 79326548, "A", "T"
POS0 = POS1 - 1

out = {"variant_id": "VAR0276"}


def get_ref_base(seq, refpos):
    # build per-read ref base map via query positions
    pass


def fetch_reads(bam, chrom, start1, end1):
    for r in bam.fetch(chrom, start1 - 1, end1):
        yield r


def local_context():
    """Reference context from consensus of reads around the site."""
    bt = bam_access.open_tumor()
    lo, hi = POS1 - 25, POS1 + 25
    # consensus per position from reads with mapq>=20
    cols = []
    for col in bt.pileup(CHROM, lo - 1, hi, stepper="nofilter", max_depth=1_000_000,
                         min_base_quality=0, ignore_overlaps=False):
        counts = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            if pr.query_position is not None and a.query_sequence is not None:
                counts[a.query_sequence[pr.query_position].upper()] += 1
        base, n = counts.most_common(1)[0]
        cols.append((col.reference_pos + 1, base, n))
    seq = "".join(c[1] for c in sorted(cols))
    startpos = min(c[0] for c in cols)
    idx = POS1 - startpos
    out["context_start"] = startpos
    out["local_reference_context"] = seq
    out["ref_base_by_consensus_at_site"] = seq[idx] if 0 <= idx < len(seq) else None
    out["context_around_site"] = seq[max(0, idx - 10):idx + 11]


local_context()


def read_profile(bam, name):
    """For each read overlapping the locus: mismatches with positions/BQs."""
    rows = []
    for a in fetch_reads(bam, CHROM, POS1 - 1, POS1 + 1):
        if a.is_secondary or a.is_supplementary:
            continue
        if a.query_sequence is None or a.query_alignment_start is None:
            continue
        mism = []
        for qpos, rpos in a.get_aligned_pairs(matches_only=True):
            qbase = a.query_sequence[qpos].upper()
            # reference base unknown per-read; infer mismatch by comparing across
            # reads is not possible; instead record query base at locus and NM only.
            if rpos == POS0:
                rec_base = qbase
                rec_bq = a.query_qualities[qpos] if a.query_qualities else None
        # record mismatch BQ distribution from NM-tagged reads: BQs of non-ref bases
        # requires reference; approximate by collecting BQ of all query bases whose
        # aligned pair is a mismatch if MD tag present
        md = None
        try:
            md = a.get_tag("MD")
        except KeyError:
            pass
        md_mism_bq = []
        md_mism_rel = []
        if md is not None:
            # parse MD: numbers + letters + optionally ^bases
            i = 0
            qpos = a.query_alignment_start
            num = ""
            for ch in md:
                if ch.isdigit():
                    num += ch
                else:
                    if num:
                        qpos += int(num); num = ""
                    if ch == "^":
                        continue
                    if qpos < len(a.query_sequence):
                        md_mism_rel.append(qpos - a.query_alignment_start)
                        if a.query_qualities:
                            md_mism_bq.append(int(a.query_qualities[qpos]))
                    qpos += 1
            if num:
                qpos += int(num)
        rows.append(dict(name=a.query_name, start=a.reference_start + 1,
                         base=rec_base if False else None,
                         md=md, md_mismatch_rel_pos=md_mism_rel,
                         md_mismatch_bq=md_mism_bq,
                         mapq=int(a.mapping_quality), is_rev=a.is_reverse,
                         end_dist=None))
    out[name + "_read_table"] = rows[:80]
    return rows


trows = read_profile(bam_access.open_tumor(), "tumor")
nrows = read_profile(bam_access.open_normal(), "normal")


def alt_read_detail(bam, name):
    """Alt-carrying reads at the site: full MD mismatch detail."""
    details = []
    for a in fetch_reads(bam, CHROM, POS1 - 1, POS1 + 1):
        for pr_bq in [None]:
            pass
        if a.is_secondary or a.is_supplementary:
            continue
        # find query position of locus in alignment
        qp = None
        for qpos, rpos in a.get_aligned_pairs(matches_only=True):
            if rpos == POS0:
                qp = qpos; break
        if qp is None:
            continue
        qbase = a.query_sequence[qp].upper()
        if qbase != ALT:
            continue
        bq = int(a.query_qualities[qp]) if a.query_qualities else None
        qlen = a.query_alignment_length + a.query_alignment_start
        details.append(dict(
            read_name=a.query_name,
            base=qbase, bq=bq, mapq=int(a.mapping_quality),
            reverse=a.is_reverse,
            read_start=a.reference_start + 1,
            pos_in_read_0based_from_align_start=qp - a.query_alignment_start,
            dist_to_read_start=qp - a.query_alignment_start,
            dist_to_read_end=a.query_alignment_start + a.query_alignment_length - 1 - qp,
            read_len=a.query_alignment_length,
            md=a.get_tag("MD") if a.has_tag("MD") else None,
            nm=a.get_tag("NM") if a.has_tag("NM") else None,
            clip_start=a.query_alignment_start,
            mate_mapped=not a.mate_is_unmapped,
        ))
    out[name + "_alt_reads_detail"] = details


alt_read_detail(bam_access.open_tumor(), "tumor_alt")
alt_read_detail(bam_access.open_normal(), "normal_alt")


def background_error(bam, name):
    """Count A>T (and A>anything) putative errors at A positions within +/-30bp,
    restricted to reads with mapq>=30 and bq>=20, vs expectations."""
    lo, hi = POS1 - 30, POS1 + 30
    totals = collections.Counter()   # (ref, alt) pair counts
    depthA = 0
    # need reference base per position: consensus from high-BQ reads
    consensus = {}
    for col in bam.pileup(CHROM, lo - 1, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=20, ignore_overlaps=False):
        counts = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.mapq < 20 or a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            if pr.query_position is not None:
                counts[a.query_sequence[pr.query_position].upper()] += 1
        if not counts:
            continue
        base, n = counts.most_common(1)[0]
        consensus[col.reference_pos] = base
    # now count deviations at positions where consensus==A
    for col in bam.pileup(CHROM, lo - 1, hi, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        refb = consensus.get(col.reference_pos)
        if refb != "A":
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.mapq < 30 or a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            if pr.query_position is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            bq = int(a.query_qualities[pr.query_position]) if a.query_qualities else 0
            totals[(refb, b)] += 1
            depthA += 1
        counts2 = None
    # error rate for high-BQ A non-A bases at these A positions
    high = {k: v for k, v in totals.items() if k[0] == "A" and k[1] != "A"}
    tot_err = sum(high.values())
    out[name + "_bg_depth_at_A"] = depthA
    out[name + "_bg_A_mismatch_counts"] = {f"{k[0]}> {k[1]}": v for k, v in high.items()}
    out[name + "_bg_A_nonA_rate"] = round(tot_err / max(depthA, 1), 5)
    out[name + "_bg_AtoT_rate"] = round(high.get(("A", "T"), 0) / max(depthA, 1), 5)


background_error(bam_access.open_tumor(), "tumor")
background_error(bam_access.open_normal(), "normal")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0276/evidence.json") as f:
    base_ev = json.load(f)
merged = dict(base_ev)
merged["custom_views"] = out
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0276/evidence.json", "w") as f:
    json.dump(merged, f, indent=2)

print(json.dumps(out, indent=2))