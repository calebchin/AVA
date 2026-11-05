"""VAR0317 custom extractor: copies features from the shared script and adds
extra read-level context features for the blind adjudication.

Changes vs shared scripts/extract_pileup_features.py (kept unmodified):
  1. Background per-read NM distribution over ref + alt primary reads at the
     locus (tumor + normal), plus softclip background -- to contextualize
     alt NM median 5.5.
  2. A +/-60bp window scan from a reads-based consensus: for each position the
     depth and count of non-consensus bases in tumor AND normal, to spot
     neighboring variant / clustered-mismatch (mapping artifact) context.
  3. Per-alt-read extra detail: full fragment/mate info (mate start, whether the
     mate also spans the site), mismatch positions vs the local consensus,
     adjacent base qualities around the alt position.
  4. Local consensus sequence context (consensus ref base +/-10bp, for
     homopolymer / repeat-context judgement) derived from the reads themselves.
No annotation, no caller output, alignment files only via bam_access.
"""
import json, os, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr18", 44569722, "G", "T"
POS0 = POS1 - 1
WIN = 60
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0317/evidence_extra.json"


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam, chrom, start0, end0):
    """All primary reads overlapping [start0, end0)."""
    reads = []
    for aln in bam.fetch(chrom, start0, end0):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
            continue
        reads.append(aln)
    return reads


def base_at(aln, refpos0):
    """Aligned query base + quality at a reference position (None if del/skip)."""
    if not (aln.reference_start <= refpos0 < aln.reference_end or False):
        pass
    for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
        if rpos == refpos0:
            if aln.query_sequence is None or qpos >= len(aln.query_sequence):
                return None, None
            bq = None
            if aln.query_qualities is not None:
                bq = int(aln.query_qualities[qpos])
            return aln.query_sequence[qpos].upper(), bq
    return None, None


def consensus_and_counts(reads, start0, end0):
    """Per-position consensus base, depth, and non-consensus counts."""
    poss = range(start0, end0)
    obs = {p: {} for p in poss}
    for aln in reads:
        if aln.reference_end is None or aln.reference_start is None:
            continue
        if aln.reference_end < start0 or aln.reference_start > end0 - 1:
            continue
        for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
            if rpos in obs and aln.query_sequence is not None:
                b = aln.query_sequence[qpos].upper()
                obs[rpos][b] = obs[rpos].get(b, 0) + 1
    cons = {}
    for p in poss:
        c = obs[p]
        if not c:
            continue
        cons[p] = (max(c, key=lambda k: c[k]), sum(c.values()), c)
    return cons


def nm_dist(reads, refpos0):
    nms, scs = [], []
    for aln in reads:
        try:
            nms.append(int(aln.get_tag("NM")))
        except KeyError:
            pass
        scs.append(softclip_len(aln))
    return nms, scs


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


report = dict(variant_id="VAR0317", extra_features_note="custom copy of extractor features")
s0 = POS0 - WIN
e0 = POS0 + WIN + 1

samples = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    win_reads = collect(bam, CHROM, s0, e0)
    cons = consensus_and_counts(win_reads, s0, e0)
    # local sequence context around the variant (consensus)
    ctx = "".join(cons.get(p, ("N",))[0] for p in range(POS0 - 10, POS0 + 11))
    # alternate-count scan across window (positions with >2 non-consensus reads)
    scan = []
    for p in range(s0, e0):
        if p not in cons:
            continue
        cb, depth, counts = cons[p]
        altc = {b: n for b, n in counts.items() if b != cb}
        if sum(altc.values()) >= 2:
            scan.append(dict(pos=p + 1, consensus=cb, depth=depth,
                             counts=dict(counts),
                             nonconsensus=sum(altc.values())))
    # locus-level per-read detail
    site_reads = []
    detail = []
    for aln in win_reads:
        b, bq = base_at(aln, POS0)
        if b is None:
            continue
        site_reads.append((aln, b, bq))
    alt_list = []
    ref_nms = []
    for aln, b, bq in site_reads:
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        if b == REF:
            ref_nms.append(nm)
        if b == ALT:
            qlen = aln.query_length or (len(aln.query_sequence) if aln.query_sequence else None)
            qpos = None
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if rp == POS0:
                    qpos = qp
            # mismatch positions vs local consensus
            mm = []
            local_cons = cons
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if s0 <= rp < e0 and rp in local_cons and aln.query_sequence is not None:
                    lb = local_cons[rp][0]
                    if aln.query_sequence[qp].upper() != lb:
                        mm.append(rp - POS0)
            adj = {}
            for off in (-2, -1, 1, 2):
                bp, bbq = base_at(aln, POS0 + off)
                adj[off] = bbq
            mate_spans_site = False
            mate_pos = None
            try:
                if aln.next_reference_name == CHROM or aln.next_reference_id == aln.reference_id:
                    mate_pos = aln.next_reference_start
                    if aln.query_length and mate_pos is not None:
                        mate_spans_site = mate_pos <= POS0 < mate_pos + aln.query_length
            except Exception:
                pass
            alt_list.append(dict(
                name=aln.query_name, strand=("-" if aln.is_reverse else "+"),
                bq=bq, mapq=int(aln.mapping_quality), ref_start=int(aln.reference_start),
                qlen=qlen, qpos=qpos, end_dist=(min(qpos, qlen - 1 - qpos) if (qpos is not None and qlen) else None),
                nm=nm, softclip=softclip_len(aln), is_dup=aln.is_duplicate,
                is_rev=aln.is_reverse,
                mate_start=mate_pos, mate_spans_site=mate_spans_site,
                mismatch_offsets_vs_consensus=mm, adjacent_bq=adj))
    nms_all, scs_all = nm_dist([a for a, _, _ in site_reads], POS0)
    # normal-style depth via pileup (primary, matching shared extractor def)
    samples[name] = dict(
        local_consensus_ctx_minus10_plus10=ctx,
        consensus_is_ref_at_locus=(cons.get(POS0, ("?",))[0] == REF),
        locus_depth=len(site_reads),
        locus_ref=sum(1 for _, b, _ in site_reads if b == REF),
        locus_alt=sum(1 for _, b, _ in site_reads if b == ALT),
        locus_other={b: n for b, n in Counter(b for _, b, _ in site_reads).items()
                     if b not in (REF, ALT)},
        nm_all=agg(nms_all), softclip_all=agg(scs_all),
        nm_ref=agg(ref_nms),
        alt_reads=alt_list,
        window_nonconsensus_positions=scan)
    bam.close()

report["samples"] = samples
with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)

for name, s in samples.items():
    print(f"== {name}: depth={s['locus_depth']} ref={s['locus_ref']} alt={s['locus_alt']} "
          f"other={s['locus_other']} consensus@locus_ok={s['consensus_is_ref_at_locus']}")
    print(f"   ctx[{POS1-10}..{POS1+10}] = {s['local_consensus_ctx_minus10_plus10']}")
    print(f"   NM all: {s['nm_all']}  NM ref: {s['nm_ref']}  softclip all: {s['softclip_all']}")
    for r in s["alt_reads"]:
        print(f"   ALT read {r['name']} {r['strand']} bq={r['bq']} mq={r['mapq']} start={r['ref_start']} "
              f"enddist={r['end_dist']} nm={r['nm']} sc={r['softclip']} dup={r['is_dup']} "
              f"mm_off={r['mismatch_offsets_vs_consensus']} adjBQ={r['adjacent_bq']} "
              f"mate_start={r['mate_start']} mate_spans={r['mate_spans_site']}")
    print(f"   window positions with >=2 non-consensus reads: "
          f"{[(d['pos'], d['nonconsensus'], d['counts']) for d in s['window_nonconsensus_positions']]}")