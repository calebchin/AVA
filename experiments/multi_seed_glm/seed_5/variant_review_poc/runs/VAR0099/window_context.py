#!/usr/bin/env python
# VAR0099 window/context pass 2: direct-offset contexts (all cigars are pure M) +
# pileup-column window scan for background non-ref signal +-300bp.
import sys, json, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr14", 25862917
POS0 = POS1 - 1
out = {}

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # contexts from alt reads (direct offset; cigars here are pure M)
    ctxs = []
    for a in bam.fetch(CHROM, POS0, POS0+1):
        if a.is_secondary or a.is_supplementary or a.query_sequence is None:
            continue
        qp = POS0 - a.reference_start
        if qp < 0 or POS0 >= a.reference_end: continue
        if a.query_sequence[qp].upper() != "A": continue
        lo = max(0, qp-7); hi = min(len(a.query_sequence), qp+8)
        ctxs.append(dict(read=a.query_name, dup=bool(a.is_duplicate),
                         left=a.query_sequence[lo:qp], alt="A",
                         right=a.query_sequence[qp+1:hi],
                         bqL=[int(x) for x in a.query_qualities[lo:qp]],
                         bqR=[int(x) for x in a.query_qualities[qp+1:hi]]))
    # window scan +-300bp via pileup: count non-majority bases with bq>=30
    win = []
    for col in bam.pileup(CHROM, POS0-300, POS0+300, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        c = collections.Counter()
        bqmap = []
        for pr in col.pileups:
            if pr.query_position is None or pr.alignment.query_sequence is None: continue
            b = pr.alignment.query_sequence[pr.query_position].upper()
            q = int(pr.alignment.query_qualities[pr.query_position])
            if pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                continue
            c[b] += 1
            bqmap.append((b, q))
            if col.reference_pos == POS0 and b == "A" and q >= 30:
                pass
        if not c: continue
        refb, n = c.most_common(1)[0]
        if n < 20: continue
        nonref = [q for b, q in bqmap if b != refb and q >= 30]
        if nonref:
            win.append([col.reference_pos - POS0, refb, {b: v for b, v in c.items()}, len(nonref)])
    out[name] = dict(alt_ctx=ctxs, window_nonref=sorted(win, key=lambda w: -w[3]))
    print("==", name)
    for d in ctxs:
        s = d["left"] + "[" + d["alt"] + "]" + d["right"]
        print(" ctx: %-24s dup=%s  %s" % (s, d["dup"], "".join(s.split("[A]"))))
    print(" window nonref cols (offset, refb, counts, nQ30nonref):")
    for w in out[name]["window_nonref"][:15]:
        print("  ", w)

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0099/custom_view2.json","w"), indent=1)