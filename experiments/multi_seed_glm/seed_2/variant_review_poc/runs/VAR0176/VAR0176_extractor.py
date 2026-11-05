#!/usr/bin/env python
"""VAR0176 supplementary context analysis (my modified copy of the shared extractor).

Changes vs the shared script: adds (a) NM/softclip background on REF reads at the
site (so alt NM=2 can be compared with the regional baseline), (b) a +-30bp window
scan of mismatch positions shared among alt reads (detects a co-migrating nearby
variant / repeat-induced misalignment), (c) read-length and mate info for alt reads.
"""
import json, os, sys, statistics as st, collections, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 3410974, "C", "T"
POS0 = POS1 - 1
W = 30  # window bp on each side


def agg(v):
    v = [x for x in v if x is not None]
    if not v:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(v), mean=round(float(st.mean(v)), 3), median=round(float(st.median(v)), 3),
                min=float(min(v)), max=float(max(v)))


def analyze(bam, tag):
    out = {"sample": tag}
    pos0 = POS0
    reads = []
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            reads.append(pr)
    ref_r, alt_r = [], []
    for pr in reads:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        q = pr.query_position
        if q is None or aln.query_sequence is None:
            continue
        base = aln.query_sequence[q].upper()
        (alt_r if base == ALT else ref_r if base == REF else []).append(
            dict(base=base, rev=aln.is_reverse, qpos=q))
    # keep aln refs separately
    ref_alns = [(pr.alignment, pr.query_position) for pr in reads
                if pr.query_position is not None and pr.alignment.query_sequence is not None
                and not (pr.alignment.is_secondary or pr.alignment.is_supplementary)
                and pr.alignment.query_sequence[pr.query_position].upper() == REF]
    alt_alns = [(pr.alignment, pr.query_position) for pr in reads
                if pr.query_position is not None and pr.alignment.query_sequence is not None
                and not (pr.alignment.is_secondary or pr.alignment.is_supplementary)
                and pr.alignment.query_sequence[pr.query_position].upper() == ALT]

    def nm_of(a):
        try:
            return int(a.get_tag("NM"))
        except KeyError:
            return None

    out["ref_read_bg"] = dict(n=len(ref_alns), nm=agg([nm_of(a) for a, _ in ref_alns]),
                              softclip=agg([sum(l for op, l in (a.cigartuples or []) if op == 4)
                                            for a, _ in ref_alns]),
                              mapq=agg([a.mapping_quality for a, _ in ref_alns]),
                              readlen=agg([a.query_length for a, _ in ref_alns]))
    out["alt_read_bg"] = dict(n=len(alt_alns), nm=agg([nm_of(a) for a, _ in alt_alns]),
                              readlen=agg([a.query_length for a, _ in alt_alns]))

    # Mismatch positions per read inside +-W window: which offsets (read coords /
    # ref coords) deviate from reference base?
    def mismatch_positions(a, qpos_var):
        """Return {ref_pos: altbase} for mismatches within +-W of variant."""
        mm = {}
        seq, quals = a.query_sequence, a.query_qualities
        for op, l in (a.cigartuples or []):
            pass
        ap = a.get_aligned_pairs(with_seq=True)
        if ap is None:
            return mm
        for qp, rp, sb in ap:
            if rp is None or qp is None or sb is None:
                continue
            if abs(rp - POS0) > W:
                continue
            b = seq[qp].upper()
            sb = sb.upper()
            if b != sb:
                mm[rp + 1] = (b, (quals[qp] if quals else None))
        return mm

    alt_mm = [mismatch_positions(a, q) for a, q in alt_alns]
    # positions (besides the variant itself) mismatched in MOST alt reads
    shared = {}
    for mm in alt_mm:
        for rp, (b, bq) in mm.items():
            if rp == POS1:
                continue
            shared.setdefault(rp, []).append((b, bq))
    out["alt_shared_other_mismatches"] = {
        str(rp): dict(count=len(v), bases=collections.Counter(b for b, _ in v),
                      median_bq=(st.median(float(q) for _, q in v if q is not None) if v and all(q is not None for _, q in v) else None),
                      min_bq=min((float(q) for _, q in v if q is not None), default=None))
        for rp, v in shared.items() if len(v) >= 3}

    # ref reads: same-position mismatch scan for baseline
    ref_mm_pos = collections.Counter()
    for a, _ in ref_alns:
        for rp in mismatch_positions(a, None):
            if rp == POS1:
                continue
            ref_mm_pos[rp] += 1
    out["ref_reads_mismatch_hotspots_gt3"] = {str(rp): c for rp, c in ref_mm_pos.items() if c >= 3}

    # fragment-level: distinct (start,end,strand) pairs for alt reads
    frags = collections.Counter()
    for a, _ in alt_alns:
        frags[(a.reference_start, a.reference_end, "-" if a.is_reverse else "+")] += 1
    out["alt_fragment_level"] = dict(
        distinct_fragment_records=len(frags),
        fragment_records=[dict(start=k[0], end=k[1], strand=k[2], n=v) for k, v in frags.items()])

    # alt base quality at site + neighbours in window (base composition per position)
    out["alt_per_read"] = [dict(qpos_at_var=q, read_start=a.reference_start + 1,
                                read_end=(a.reference_end + 1 if a.reference_end else None),
                                rev=a.is_reverse, mapq=a.mapping_quality, nm=nm_of(a),
                                mismatches_in_window=mismatch_positions(a, q))
                           for a, q in alt_alns]
    return out


def open_with_retry(fn, tries=5, wait=10):
    last = None
    for i in range(tries):
        try:
            fh = fn()
            return fh
        except Exception as e:  # transient network/BGZF failure
            last = e
            print(f"retry {i + 1}: {e}", file=sys.stderr)
            time.sleep(wait)
    raise last


t = None
for i in range(5):
    try:
        bt = open_with_retry(bam_access.open_tumor)
        t = analyze(bt, "tumor"); bt.close(); break
    except Exception as e:
        print(f"tumor attempt {i + 1} failed: {e}", file=sys.stderr); time.sleep(10)
n = None
for i in range(5):
    try:
        bn = open_with_retry(bam_access.open_normal)
        n = analyze(bn, "normal"); bn.close(); break
    except Exception as e:
        print(f"normal attempt {i + 1} failed: {e}", file=sys.stderr); time.sleep(10)
if t is None or n is None:
    sys.exit(1)

report = dict(variant_id="VAR0176", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
              window_bp=W, tumor=t, normal=n)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0176/evidence_custom.json", "w") as fh:
    json.dump(report, fh, indent=2, default=str)

for tag, s in (("TUMOR", t), ("NORMAL", n)):
    print(f"[{tag}] ref_bg: {json.dumps(s['ref_read_bg'])}")
    print(f"[{tag}] alt_bg: {json.dumps(s['alt_read_bg'])}")
    print(f"[{tag}] alt_shared_other_mismatches: {json.dumps(s['alt_shared_other_mismatches'], default=str)}")
    print(f"[{tag}] ref_mismatch_hotspots:>3: {json.dumps(s['ref_reads_mismatch_hotspots_gt3'])}")
    print(f"[{tag}] alt_fragment_records: {json.dumps(s['alt_fragment_level'], default=str)}")