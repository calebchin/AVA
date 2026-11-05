#!/usr/bin/env python
"""Extra read-level views for VAR0296 chr1:89392027 T>A. Uses shared bam_access helper only."""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr1", 89392027 - 1
REF, ALT = "T", "A"

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(name=aln.query_name, mapq=int(aln.mapping_quality),
                       is_rev=aln.is_reverse, mate_rev=aln.mate_is_reverse,
                       dup=bool(aln.is_duplicate), sec=bool(aln.is_secondary),
                       supp=bool(aln.is_supplementary), proper=bool(aln.is_proper_pair),
                       start=aln.reference_start, cigar_len=aln.reference_length,
                       tlen=aln.template_length)
            if qpos is not None and aln.query_sequence is not None:
                seq = aln.query_sequence
                quals = aln.query_qualities
                rec["base"] = seq[qpos].upper()
                rec["bq"] = int(quals[qpos]) if quals is not None else None
                rec["qpos"] = qpos
                rec["rlen"] = len(seq)
                rec["end_dist"] = min(qpos, len(seq) - 1 - qpos)
                # local BQ context: 5bp window around qpos
                lo, hi = max(0, qpos - 2), min(len(seq), qpos + 3)
                rec["bq_ctx"] = [int(q) for q in quals[lo:hi]]
                # local sequence context (ref side)
                rec["seq_ctx"] = seq[max(0, qpos-5):qpos] + "[" + seq[qpos] + "]" + seq[qpos+1:qpos+6]
                # NM and extra mismatches: count other mismatches vs reference read? use NM tag
                try:
                    rec["nm"] = int(aln.get_tag("NM"))
                except KeyError:
                    rec["nm"] = None
                # mismatch positions relative to read via comparison to aligned pairs
                mism = []
                if aln.cigartuples and quals is not None:
                    rq = aln.reference_start
                    for op, l in aln.cigartuples:
                        if op == 0:
                            mism.append((rq, 0))  # placeholder: we do per-base compare below instead
                            rq += l
                        elif op == 1:
                            rq += 0
                        elif op in (2, 3):
                            rq += l
                rec["cigar"] = aln.cigartuples
            else:
                rec["base"] = None
            out.append(rec)
    return out

def summarize(label, recs):
    bases = {}
    for r in recs:
        bases[r["base"]] = bases.get(r["base"], 0) + 1
    alt = [r for r in recs if r.get("base") == ALT]
    ref = [r for r in recs if r.get("base") == REF]
    ref_ed = [r["end_dist"] for r in ref if r.get("end_dist") is not None]
    alt_ed = [r["end_dist"] for r in alt if r.get("end_dist") is not None]
    print(f"== {label}: reads={len(recs)} bases={ {k: v for k, v in sorted(bases.items(), key=lambda kv: -kv[1])} }")
    if ref_ed:
        ref_ed_s = sorted(ref_ed)
        print(f"   REF end_dist: med={st.median(ref_ed_s):.1f} mean={st.mean(ref_ed_s):.1f} min={min(ref_ed_s)} max={max(ref_ed_s)} "
              f"frac<=5={sum(e<=5 for e in ref_ed_s)/len(ref_ed_s):.3f} frac<=10={sum(e<=10 for e in ref_ed_s)/len(ref_ed_s):.3f} frac<=30={sum(e<=30 for e in ref_ed_s)/len(ref_ed_s):.3f}")
    if alt:
        qs = [r["qpos"] for r in alt if r.get("qpos") is not None]
        rlens = [r["rlen"] for r in alt if r.get("rlen")]
        print(f"   ALT qpos (offset in read): {sorted(qs)}  rlen={set(rlens)}")
        print(f"   ALT read detail:")
        for r in sorted(alt, key=lambda x: (x["start"], x["qpos"] or 0)):
            print(f"     {r['name']} start={r['start']} rev={r['is_rev']} bq={r['bq']} mapq={r['mapq']} "
                  f"nm={r['nm']} dup={r['dup']} tlen={r['tlen']} mate_rev={r['mate_rev']} qpos={r.get('qpos')} "
                  f"end_dist={r.get('end_dist')} cig={r.get('cigar')} ctx={r.get('seq_ctx')}")
        # pairing: same fragment both reads ALT?
        names = {}
        for r in alt:
            names.setdefault(r["name"].split("/")[0] if "/" in r["name"] else r["name"], []).append(r)
        # overlapping pairs: dedupe by name
        print(f"   ALT distinct read names={len(names)}")
    if ref:
        nms = [r["nm"] for r in ref if r.get("nm") is not None]
        if nms:
            print(f"   REF NM: med={st.median(nms)} mean={st.mean(nms):.2f} max={max(nms)} frac<=1={sum(n<=1 for n in nms)/len(nms):.3f}")

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    recs = collect(bam)
    summarize(label, recs)
    bam.close()

# Positional mismatch profile: for each read, list mismatched bases + their positions relative to this locus
def mismatch_positions(bam):
    """For a window around the locus, list per-read mismatch sites vs reference sequence."""
    # fetch reference via pysam fetch sequence? bam_access may not give faidx; instead
    # use a consensus approach: majority base per column = reference proxy.
    win = 30
    ref_b = bam_access.open_tumor()
    cols = {}
    depth_cols = {}
    sam = ref_b
    for col in sam.pileup(CHROM, POS0 - win, POS0 + win + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        refb = {}
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            b = a.query_sequence[q].upper()
            bqv = int(a.query_qualities[q]) if a.query_qualities else 0
            refb[b] = refb.get(b, 0) + (max(0, min(40, bqv)))
        best = max(refb.items(), key=lambda kv: kv[1])
        cols[col.reference_pos] = best[0]
    ref_b.close()
    print(f"\n== Positional mismatch profile (window ±{win}), ref proxy = majority base")
    for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
        bam = opener()
        per_alt = {}
        for col in bam.pileup(CHROM, POS0 - win, POS0 + win + 1, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            p = col.reference_pos
            refbase = cols.get(p)
            if refbase is None:
                continue
            for pr in col.pileups:
                a = pr.alignment
                q = pr.query_position
                if q is None or a.query_sequence is None:
                    continue
                b = a.query_sequence[q].upper()
                if b != refbase:
                    recname = a.query_name
                    is_alt_read = False
                    per_alt.setdefault((label, recname), []).append((p - POS0, refbase, b, int(a.query_qualities[q]) if a.query_qualities else None))
        # for each read at the site carrying ALT
        print(f"  -- {label}: reads-with-mismatches in window: {len(per_alt)}")
        alt_read_names = set()
        for label2, recname, ms in ((l, n, m) for (l, n), m in per_alt.items()):
            if label2 != label:
                continue
            if any((dp == 0 and al == ALT) for dp, rf, al, bq in ms):
                alt_read_names.add(recname)
        for recname in sorted(alt_read_names):
            ms = per_alt[(label, recname)]
            print(f"    {recname}: " + " ".join(f"{dp:<+d}{rf}>{al}(q{bq})" for dp, rf, al, bq in sorted(ms)))
        bam.close()

mismatch_positions(None)