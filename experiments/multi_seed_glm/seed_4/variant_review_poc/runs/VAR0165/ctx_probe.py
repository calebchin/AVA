#!/usr/bin/env python
"""Context probe for VAR0165 chr5:31087592 A>C: read structure + local mismatch context."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr5", 31087592
POS0 = POS1 - 1

WINDOW = 15  # bp either side of variant for mismatch context

def probe(bam, tag):
    out = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(
                tag=tag, name=aln.query_name, strand="-" if aln.is_reverse else "+",
                mapq=aln.mapping_quality, cigar=aln.cigarstring,
                rstart=int(aln.reference_start), rend=int(aln.reference_end),
                qlen=aln.query_length, qpos=qpos,
            )
            seq = aln.query_sequence
            quals = aln.query_qualities
            if qpos is not None and seq is not None:
                rec["base"] = seq[qpos].upper()
                rec["bq"] = quals[qpos] if quals else None
                # collect bases + quals around the variant in this read
                ctx = {}
                for d in range(-WINDOW, WINDOW + 1):
                    r = POS0 + d
                    # build ref-position -> qpos mapping from cigartuples
                    if aln.cigartuples:
                        p, q = aln.reference_start, 0
                        found = None
                        for op, l in aln.cigartuples:
                            if op in (0, 7, 8):  # M/=/X consume both
                                if p <= r < p + l:
                                    found = q + (r - p); break
                                p += l; q += l
                            elif op in (1, 4):    # I/S consume query only
                                q += l
                            elif op in (2, 3):    # D/N consume ref only
                                p += l
                        ctx[d] = found
                    else:
                        ctx[d] = None
                    qs = r - POS0 + qpos  # simple shift fallback ignored; use mapped
                ctxseq, ctxq = [], []
                match = collections.Counter()
                for d, q in ctx.items():
                    if q is None:
                        ctxseq.append("-"); ctxq.append(None); continue
                    b = seq[q].upper(); bq = quals[q] if quals else None
                    ctxseq.append(b); ctxq.append(bq)
                    if d != 0:
                        match[b] += 1
                rec["ctx"] = "".join(ctxseq[:WINDOW]) + "[" + "".join(ctxseq[WINDOW:WINDOW+1]) + "]" + "".join(ctxseq[WINDOW+1:])
                near_mis = sum(v for k, v in match.items() if k not in ("A",))  # rough: non-A near variant
                rec["nonA_near"] = near_mis
            else:
                rec["base"] = None
                rec["ctx"] = None
                rec["nonA_near"] = None
            out[aln.query_name + ":" + str(rec["strand"]) + ":" + str(rec["rstart"])] = rec
    return out

bt = bam_access.open_tumor(); bn = bam_access.open_normal()
t = probe(bt, "T"); n = probe(bn, "N")
bt.close(); bn.close()

report = dict(tumor=list(t.values()), normal=list(n.values()))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0165/ctx_probe.json", "w") as fh:
    json.dump(report, fh, indent=2)

def summary(recs, tag):
    print(f"== {tag} : {len(recs)} reads ==")
    altc = [r for r in recs if r.get("base") == "C"]
    refc = [r for r in recs if r.get("base") == "A"]
    print(f"  alt(C) reads: {len(altc)}  ref(A) reads: {len(refc)}")
    for r in altc:
        print(f"   C {r['name'][:20]:20s} {r['strand']} mq={r['mapq']:3d} bq={r['bq']} cigar={r['cigar']} "
              f"len={r['qlen']} qpos={r['qpos']} rspan={r['rstart']}-{r['rend']} "
              f"ctx5={r['ctx'] if r['ctx'] else ''} nonA_near15={r['nonA_near']}")
        a = aln = None
    for r in refc:
        a = 1
    # ref-strand breakdown & local error rate on ref forward reads
    fwd_ref = [r for r in refc if r["strand"] == "+"]
    rev_ref = [r for r in refc if r["strand"] == "-"]
    print(f"   ref strand +/-= {len(fwd_ref)}/{len(rev_ref)}")

summary(list(t.values()), "TUMOR")
summary(list(n.values()), "NORMAL")