#!/usr/bin/env python
# VAR0099 custom read-level views (written by reviewer agent).
# Uses bam_access helper only; reads nothing else from disk.
import sys, os, json, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr14", 25862917
POS0 = POS1 - 1
REF, ALT = "T", "A"

out = {}

def reads_at(bam, lo, hi):
    return [a for a in bam.fetch(CHROM, lo, hi) if not (a.is_secondary or a.is_supplementary)]

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    info = {}
    # ref base actually observed at pos (all reads, min BQ0)
    bases = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if pr.query_position is None:
                continue
            qp = pr.query_position
            bases.append((a.query_sequence[qp].upper(), int(a.query_qualities[qp]),
                          a.is_reverse, a.mapping_quality, a.is_duplicate))
    obs = Counter(b for b,_,_,_,_ in bases)
    info["all_base_counts"] = dict(obs)
    # BQ of ref-base reads split by strand (would a fwd/rev BQ asymmetry hide fwd alt?)
    bystrand = defaultdict(list)
    for b,q,r,m,d in bases:
        if b == REF:
            bystrand["fwd" if not r else "rev"].append(q)
    info["ref_bq_by_strand"] = {k: (len(v), st.median(v), min(v)) for k,v in bystrand.items()}

    # alt reads: full detail incl. mate, mismatch positions, local context
    altdetail = []
    for a in reads_at(bam, POS0, POS0+1):
        if a.reference_start <= POS0 < a.reference_end:
            qp = POS0 - a.reference_start
            try:
                seq = a.query_sequence
            except Exception:
                seq = None
            if seq is None: continue
            if seq[qp].upper() != ALT: continue
            q = a.query_qualities
            # mismatch positions from MD tag
            mm = []
            try:
                md = a.get_tag("MD")
                # walk MD vs CIGAR to get ref positions of mismatches
                import re
                ref_i = 0; qi = 0
                ci = 0
                cig = a.cigartuples
                mdpos = 0
                md = md.upper()
                # parse MD tokens and cigar together is complex; simpler: use get_aligned_pairs
                for rp, qq in a.get_aligned_pairs():
                    if rp is None or qq is None: continue
                    if rp != POS0 and qq is not None and rp is not None:
                        s = a.query_sequence[qq]
                        # need reference base; get from MD walk instead
                # fallback: use MD string to count mismatches & nearest mismatch distance
                # count X tokens
                # build ref-position mismatch list via pysam
                mism = []
                for rp, qq in a.get_aligned_pairs():
                    if rp is None or qq is None: continue
                    if rp == POS0: continue
                    # reference base unknown without MD; detect mismatch by comparing to MD-built ref
                # simplest: MD tokens
                toks = re.findall(r"(\d+|[A-Z]|\^[A-Z]+)", md)
                ri = a.reference_start
                mismref = []
                for t in toks:
                    if t.isdigit():
                        ri += int(t)
                    elif t.startswith("^"):
                        ri += len(t)-1
                    else:  # single-base mismatch
                        mismref.append((ri, t))
                        ri += 1
                mm = [int(m[0]) for m in mismref if m[0] != POS0]
            except Exception as e:
                mm = []
                mm_err = str(e)
            # local read context +-6 bp around the alt in aligned ref coords
            ctx = []
            for rp in range(POS0-6, POS0+7):
                # find query pos via aligned pairs
                for rp2, qq in a.get_aligned_pairs():
                    if rp2 == rp and qq is not None:
                        ctx.append((rp-POS0, a.query_sequence[qq], int(a.query_qualities[qq])))
                        break
            mm_err = None
            try:
                nmv = int(a.get_tag("NM"))
            except KeyError:
                nmv = None
            altdetail.append(dict(
                read=a.query_name, strand="-" if a.is_reverse else "+",
                first=not a.is_read2, second=a.is_read2,
                mate_chr=("" if a.mate_is_unmapped else (CHROM if not a.is_proper_pair or True else "")),
                mate_start=None, bq=int(q[qp]), mq=a.mapping_quality,
                cigar=a.cigarstring, start=int(a.reference_start),
                mate_pos=None if a.mate_is_unmapped else a.next_reference_start,
                nm_tag=nmv, md_err=mm_err, mism_other=[int(x)-POS0 for x in mm],
                ctx=ctx, alt_ctx_first6="".join(c[1] for c in ctx[:7]),
            ))
    info["alt_detail"] = altdetail

    # window scan: count low-level non-ref bases in +-150bp (background error / hotspot)
    win = {"A":0,"C":0,"G":0,"T":0}
    winpos = []
    for a in reads_at(bam, POS0-150, POS0+150):
        if a.query_sequence is None: continue
        try:
            pairs = a.get_aligned_pairs()
        except Exception:
            continue
        for rp, qq in pairs:
            if rp is None or qq is None: continue
            if POS0-150 <= rp <= POS0+150:
                b = a.query_sequence[qq].upper()
                q = int(a.query_qualities[qq])
                if q >= 30:
                    win[b] += 1
                if rp != POS0 and b != REF and q >= 30 and rp not in [w[0] for w in winpos]:
                    winpos.append([rp, b, 1])
                elif rp != POS0 and b != REF and q >= 30:
                    for w in winpos:
                        if w[0]==rp: w[2]+=1
    tot = sum(win.values())
    info["window_bq30_bases"] = dict(win)
    info["window_nonref_pos_ge1read"] = sorted(winpos, key=lambda x:-x[2])[:20]
    info["window_nonref_total"] = sum(w[2] for w in winpos)
    info["window_total_bases_bq30"] = tot
    out[name] = info

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0099/custom_view.json","w"), indent=1)

for name in ("tumor","normal"):
    i = out[name]
    print("==", name)
    print(" all_base_counts:", i["all_base_counts"])
    print(" ref_bq_by_strand:", i["ref_bq_by_strand"])
    print(" window nonref pos (>=1 read, bq>=30):", i["window_nonref_pos_ge1read"][:12])
    print(" window totals: nonref", i["window_nonref_total"], "of", i["window_total_bases_bq30"])
    print(" alt_detail:")
    for d in i["alt_detail"]:
        print("  ", {k:v for k,v in d.items() if k not in ("ctx",)}, "ctx:", "".join(c[1] for c in d["ctx"]))