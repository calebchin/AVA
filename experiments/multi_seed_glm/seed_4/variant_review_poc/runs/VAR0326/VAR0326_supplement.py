#!/usr/bin/env python
"""Supplementary read-level evidence for VAR0326 chr7:115563236 C>T.

Adds features the shared extractor does not compute:
  A. NM-tag distribution of REF reads (is the alt read's NM=2 unusual?)
  B. The alt read itself: MD tag mismatch positions, local sequence context,
     mate's evidence at the locus (overlapping-pair contradiction test).
  C. Empirical background mismatch rate: across a +/-60 bp window, how often
     does a high-BQ/MQ primary read disagree with the site consensus base
     (i.e. random base-substitution error rate at this locus in this data)?
  D. C>T-specific background: of those consensus mismatches, how many are C->T?
     (deamination / cytosine-artifact signature)
  E. Homopolymer / repeat context around the locus (run-length of C and T).
Only the two alignment files are read.
"""
import os, sys, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr7", 115563236, "C", "T"
POS0 = POS1 - 1
WIN = 60
BQ_MIN, MQ_MIN = 20, 20

out = {}

# ----------
# A. NM distribution of primary ref reads + BQ of mismatches, both samples
# ----------
def ref_nm_stats(bam):
    nms, altread = [], None
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            if aln.query_sequence and pr.query_position is not None:
                base = aln.query_sequence[pr.query_position].upper()
            else:
                base = None
            if base == ALT:
                altread = aln
            elif base == REF and nm is not None:
                nms.append(nm)
    return nms, altread

# ----------
# B. alt read detail
# ----------
def alt_read_detail(bam, altread):
    d = {}
    if altread is None:
        return None
    d["name"] = altread.query_name
    d["is_reverse"] = bool(altread.is_reverse)
    d["reference_start"] = int(altread.reference_start)
    d["reference_end"] = int(altread.reference_end)
    d["read_len"] = altread.query_length
    qs = POS0 - altread.reference_start  # query offset of site (0-based, if no indels)
    d["site_query_offset"] = qs
    d["tags"] = {t: altread.get_tag(t) for t in ("NM", "MD") if altread.has_tag(t)}
    # local read sequence around the site +/-10 bp
    try:
        seq = altread.query_sequence
        if qseq_ok(qs, seq):
            d["context_10bp_ref_to_alt_site"] = seq[qs - 10: qs + 11]
    except Exception:
        pass
    # mate evidence: does the mate (same fragment) also cover the locus?
    try:
        mate = bam.mate(altread)
        d["mate_name"] = mate.query_name
        d["mate_is_reverse"] = bool(mate.is_reverse)
        d["mate_start"] = int(mate.reference_start)
        d["mate_end"] = int(mate.reference_end)
        covers = mate.reference_start <= POS0 < mate.reference_end
        d["mate_covers_locus"] = bool(covers)
        if covers and mate.query_sequence:
            for cp, pr in _align_col(mate):
                if cp == POS0:
                    d["mate_base_at_locus"] = mate.query_sequence[pr].upper()
                    d["mate_bq_at_locus"] = int(mate.query_qualities[pr])
    except Exception as e:
        d["mate_error"] = repr(e)
    return d

def qseq_ok(qs, seq):
    return 0 <= qs - 10 and qs + 11 <= len(seq)

def _align_col(read):
    """yield (ref_pos0, query_pos) for aligned blocks of a read"""
    for block_start, pos0, qpos in read.get_aligned_pairs(with_seq=False):
        if pos0 is not None and qpos is not None:
            yield pos0, qpos

# ----------
# C + D. background consensus-mismatch rate in +/-WIN bp
# ----------
def background(bam):
    mism = Counter()          # (ref_consensus -> observed) counts, BQ>=BQ_MIN MQ>=MQ_MIN
    tot = Counter()           # per ref_consensus total high-quality bases
    per_pos_err = {}          # pos1 -> number of high-q non-consensus bases
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cons = Counter()
        entries = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            if aln.mapping_quality < MQ_MIN:
                continue
            b = aln.query_sequence[qp].upper()
            q = int(aln.query_qualities[qp])
            entries.append((b, q))
            if q >= BQ_MIN:
                cons[b] += 1
        if not cons:
            continue
        cbase, cn = cons.most_common(1)[0]
        if cn < 20:               # skip weakly covered / SNP-noise columns
            continue
        for b, q in entries:
            if q >= BQ_MIN:
                tot[cbase] += 1
                if b != cbase:
                    mism[(cbase, b)] += 1
                    per_pos_err[p + 1] = per_pos_err.get(p + 1, 0) + 1
    n_alt_win = per_pos_err.get(POS1, None)
    err_total = sum(mism.values())
    base_total = sum(tot.values())
    c2t = mism.get(("C", "T"), 0)
    c_tot = tot.get("C", 0)
    return dict(window_bp=WIN, bq_min=BQ_MIN, mq_min=MQ_MIN,
                highq_bases=base_total, highq_mismatches=err_total,
                err_per_base=round(err_total / base_total, 6) if base_total else None,
                cytosine_highq_bases=c_tot, c_to_t_mismatches=c2t,
                c_to_t_per_c=round(c2t / c_tot, 6) if c_tot else None,
                mism_breakdown={f"{k[0]}>{k[1]}": v for k, v in mism.most_common(12)},
                err_bases_at_candidate_pos_in_win=n_alt_win,
                positions_with_err=len(per_pos_err))

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    nms, altread = ref_nm_stats(bam)
    s = dict(
        ref_n=len(nms),
        ref_nm_median=st.median(nms) if nms else None,
        ref_nm_mean=round(st.mean(nms), 2) if nms else None,
        ref_nm_ge3=sum(1 for n in nms if n >= 3),
        ref_nm_dist={str(k): v for k, v in Counter(nms).items()},
    )
    s["alt_read_detail"] = alt_read_detail(bam, altread)
    s["background"] = background(bam)
    out[tag] = s
    bam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "supplement.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))